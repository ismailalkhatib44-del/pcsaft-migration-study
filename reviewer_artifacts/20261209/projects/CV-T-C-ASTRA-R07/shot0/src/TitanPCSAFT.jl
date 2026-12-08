module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError
export R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const NUMBER_DENSITY_FACTOR = AVOGADRO * ANGSTROM3
const ETA_MAX = pi / (3 * sqrt(2.0))
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Each tuple is a column,
# ordered by the polynomial exponent 0:6.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891,
            -26.547362491, 97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259,
            21.419793629, -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728,
            -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485,
            -21.003576815, 26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390,
            -17.215471648, 192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530,
            20.642075974, -38.804430052, 93.626774077, -29.666905585)

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    a = Float64.(collect(value))
    all(isfinite, a) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return a
end

function _parameters(m, sigma, epsilon, kij)
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(mv)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(sv) == n && length(ev) == n ||
        throw(ArgumentError("component parameter vectors must have equal lengths"))
    all(v -> v > 0, mv) && all(v -> v > 0, sv) &&
        all(v -> v > 0, ev) ||
        throw(ArgumentError("m, sigma_A and epsilon_K must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kv[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kv[i, j] + kv[j, i]) / 2
            kv[i, j] = v
            kv[j, i] = v
        end
    end
    return Parameters(mv, sv, ev, kv)
end

function _composition(x, n)
    xv = _vector(x, "x")
    length(xv) == n ||
        throw(ArgumentError("x and component parameters must have equal lengths"))
    all(v -> v >= 0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xv)
    abs(total - 1) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xv ./ total
end

function _masses(mass, n)
    mv = _vector(mass, "molar_mass_g_mol")
    length(mv) == n ||
        throw(ArgumentError("molar masses and component parameters must have equal lengths"))
    all(v -> v > 0, mv) ||
        throw(ArgumentError("molar masses must be positive"))
    return mv
end

# This internal function deliberately permits complex, independently varied
# mole fractions. Composition derivatives are taken before enforcing sum(x)=1.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    moments = ntuple(k -> sum(x[i] * p.m[i] * d[i]^(k - 1)
                              for i in 1:n), 4)
    mb = moments[1]
    f1 = (mb - 1) / mb
    f2 = f1 * (mb - 2) / mb
    a = ntuple(k -> A0[k] + f1 * A1[k] + f2 * A2[k], 7)
    b = ntuple(k -> B0[k] + f1 * B1[k] + f2 * B2[k], 7)
    mix1 = zero(mb + T)
    mix2 = zero(mb + T)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        mix1 += w * eij
        mix2 += w * eij^2
    end
    # eta = rho_mol_m3 * packing_volume.
    packing_volume = (pi / 6) * NUMBER_DENSITY_FACTOR * moments[4]
    return (T=T, x=x, d=d, moments=moments, mb=mb,
            a=a, b=b, mix1=mix1, mix2=mix2,
            packing_volume=packing_volume, m=p.m)
end

# Reduced residual molar Helmholtz energy a = Ares/(R*T) and total Z.
# Density factors are cancelled algebraically in the hard-sphere expression.
# This also supplies the exact rho=0 limit without divisions by density.
function _kernel(c, eta)
    u = 1 - eta
    s0, s1, s2, s3 = c.moments
    r12 = s1 * s2 / (s0 * s3)
    r23 = s2^3 / (s0 * s3^2)
    ahs = 3 * eta * r12 / u + eta * r23 / u^2 +
          (r23 - 1) * log1p(-eta)
    zhs = eta / u + 3 * eta * r12 / u^2 +
          eta^2 * r23 * (3 - eta) / u^3
    zeta2 = eta * s2 / s3
    achain = zero(eta + c.mb)
    zchain = zero(eta + c.mb)
    for i in eachindex(c.x)
        di = c.d[i]
        h = di / 2
        gm1 = eta / u + h * 3 * zeta2 / u^2 +
              h^2 * 2 * zeta2^2 / u^3
        rho_dg = eta / u^2 +
                 h * (3 * zeta2 / u^2 + 6 * zeta2 * eta / u^3) +
                 h^2 * (4 * zeta2^2 / u^3 + 6 * zeta2^2 * eta / u^4)
        w = c.x[i] * (c.m[i] - 1)
        achain += w * log1p(gm1)
        zchain += w * rho_dg / (1 + gm1)
    end
    ahc = c.mb * ahs - achain
    zhc = c.mb * zhs - zchain

    I1 = c.a[7]
    I2 = c.b[7]
    D1 = 7 * c.a[7]
    D2 = 7 * c.b[7]
    for j in 6:-1:1
        I1 = I1 * eta + c.a[j]
        I2 = I2 * eta + c.b[j]
        D1 = D1 * eta + j * c.a[j]
        D2 = D2 * eta + j * c.b[j]
    end
    # D1 and D2 are d(eta*I1)/deta and d(eta*I2)/deta.
    C1 = inv(1 + c.mb * (8 * eta - 2 * eta^2) / u^4 +
             (1 - c.mb) * (20 * eta - 27 * eta^2 +
                           12 * eta^3 - 2 * eta^4) /
             (u^2 * (2 - eta)^2))
    C2 = -C1^2 *
         (c.mb * (-4 * eta^2 + 20 * eta + 8) / u^5 +
          (1 - c.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          (u^3 * (2 - eta)^3))
    number_density = 6 * eta / (pi * s3)
    adisp = -2 * pi * number_density * I1 * c.mix1 -
            pi * number_density * c.mb * C1 * I2 * c.mix2
    zdisp = -2 * pi * number_density * D1 * c.mix1 -
            pi * number_density * c.mb *
            (C1 * D2 + C2 * eta * I2) * c.mix2
    return (a=ahc + adisp, Z=1 + zhc + zdisp,
            a_hc=ahc, a_disp=adisp)
end

_pressure(c, eta) =
    R * c.T * eta / c.packing_volume * _kernel(c, eta).Z

function _pressure_derivative(c, eta)
    return imag(_pressure(c, complex(eta, COMPLEX_STEP))) / COMPLEX_STEP
end

function _check_eta(eta)
    isfinite(eta) && 0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be in [0, pi/(3*sqrt(2)))"))
end

function _chemical(c, eta, p)
    k = _kernel(c, eta)
    rho = eta / c.packing_volume
    ax = zeros(length(c.x))
    for i in eachindex(c.x)
        xc = ComplexF64.(c.x)
        xc[i] += im * COMPLEX_STEP
        cc = _context(c.T, xc, p)
        ax[i] = imag(_kernel(cc, rho * cc.packing_volume).a) / COMPLEX_STEP
    end
    common = k.a + (k.Z - 1) - sum(c.x .* ax)
    mu = ax .+ common
    pressure = R * c.T * rho * k.Z
    return (a=k.a, Z=k.Z, mu=mu, P=pressure, rho=rho)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT EOS at fixed molar density.
Return pressure in Pa, total Z, residual Helmholtz energy in J/mol, and
`converged`. Zero density is accepted as the ideal-gas limiting state.
Negative calculated pressures are possible on homogeneous EOS continuations.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xv = _composition(x, length(p.m))
    c = _context(T, xv, p)
    eta = rho * c.packing_volume
    _check_eta(eta)
    k = _kernel(c, eta)
    pressure = R * T * rho * k.Z
    all(isfinite, (pressure, k.Z, k.a)) ||
        throw(ConvergenceError("nonfinite PC-SAFT evaluation"))
    return (P_Pa=pressure, Z=k.Z, Ares_J_mol=R * T * k.a,
            rho_mol_m3=rho, eta=eta, converged=true)
end

# Bracket-preserving scalar solver, also used to locate spinodals.
function _bisect(f, lo, hi; ftol=0.0, maxiter=180)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) ||
        throw(ConvergenceError("nonfinite scalar root bracket"))
    abs(flo) <= ftol && return lo
    abs(fhi) <= ftol && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ConvergenceError("scalar root is not bracketed"))
    best = abs(flo) < abs(fhi) ? lo : hi
    fbest = min(abs(flo), abs(fhi))
    for iteration in 1:maxiter
        mid = lo + (hi - lo) / 2
        fm = f(mid)
        isfinite(fm) ||
            throw(ConvergenceError("nonfinite value during scalar root solve"))
        if abs(fm) < fbest
            best, fbest = mid, abs(fm)
        end
        abs(fm) <= ftol && return mid
        if mid == lo || mid == hi ||
           hi - lo <= 2e-14 * max(abs(mid), 1e-100)
            return best
        end
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    return best
end

function _golden_minimum(f, lo, hi)
    ratio = (sqrt(5.0) - 1) / 2
    left = hi - ratio * (hi - lo)
    right = lo + ratio * (hi - lo)
    fl, fr = f(left), f(right)
    for iteration in 1:64
        if fl < fr
            hi = right
            right, fr = left, fl
            left = hi - ratio * (hi - lo)
            fl = f(left)
        else
            lo = left
            left, fl = right, fr
            right = lo + ratio * (hi - lo)
            fr = f(right)
        end
    end
    return fl < fr ? left : right
end

function _deduplicate(values; rtol=1e-10)
    sort!(values)
    result = Float64[]
    for value in values
        if isempty(result) ||
           abs(value - result[end]) > rtol * max(abs(value), abs(result[end]), 1e-30)
            push!(result, value)
        end
    end
    return result
end

# Divide the isotherm into mechanically stable, monotone pressure segments.
# Local extremum refinement detects narrow negative-slope pockets that can
# fall between ordinary samples close to the critical point.
function _isotherm(c)
    top = ETA_MAX * (1 - 1e-10)
    grid = sort!(unique!(vcat(
        collect(range(0.0, top; length=481)),
        10.0 .^ collect(range(-14.0, log10(0.03); length=64)))))
    derivative = eta -> _pressure_derivative(c, eta)
    slopes = [derivative(eta) for eta in grid]
    all(isfinite, slopes) ||
        throw(ConvergenceError("nonfinite pressure derivative on density search interval"))
    spins = Float64[]
    for i in 1:(length(grid) - 1)
        if slopes[i] == 0
            push!(spins, grid[i])
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(spins, _bisect(derivative, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if slopes[i - 1] > 0 && slopes[i] > 0 && slopes[i + 1] > 0 &&
           slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            q = _golden_minimum(derivative, grid[i - 1], grid[i + 1])
            if derivative(q) < 0
                push!(spins, _bisect(derivative, grid[i - 1], q))
                push!(spins, _bisect(derivative, q, grid[i + 1]))
            end
        elseif slopes[i - 1] < 0 && slopes[i] < 0 && slopes[i + 1] < 0 &&
               slopes[i] > slopes[i - 1] && slopes[i] > slopes[i + 1]
            q = _golden_minimum(eta -> -derivative(eta),
                                grid[i - 1], grid[i + 1])
            if derivative(q) > 0
                push!(spins, _bisect(derivative, grid[i - 1], q))
                push!(spins, _bisect(derivative, q, grid[i + 1]))
            end
        end
    end
    spins = _deduplicate(spins)
    edges = _deduplicate(vcat([0.0], spins, [top]))
    segments = NamedTuple[]
    for i in 1:(length(edges) - 1)
        lo, hi = edges[i], edges[i + 1]
        if derivative((lo + hi) / 2) > 0
            plo, phi = _pressure(c, lo), _pressure(c, hi)
            if isfinite(plo) && isfinite(phi) && phi > plo
                push!(segments, (lo=lo, hi=hi, plo=plo, phi=phi))
            end
        end
    end
    return (context=c, segments=segments, spinodals=spins)
end

function _density_roots(iso, pressure)
    c = iso.context
    roots = Float64[]
    for seg in iso.segments
        if seg.plo <= pressure <= seg.phi
            eta = _bisect(e -> _pressure(c, e) - pressure,
                          seg.lo, seg.hi; ftol=2e-12 * max(pressure, 1.0))
            error = abs(_pressure(c, eta) - pressure)
            if eta > 0 && error <= 5e-6 + 1e-9 * pressure &&
               _pressure_derivative(c, eta) >= 0
                push!(roots, eta)
            end
        end
    end
    return _deduplicate(roots)
end

function _choose_root(c, roots, phase)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root found below close packing"))
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    gibbs = map(roots) do eta
        k = _kernel(c, eta)
        k.Z > 0 ? k.a + k.Z - 1 - log(k.Z) : Inf
    end
    return roots[argmin(gibbs)]
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve for a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects the lowest residual Gibbs energy at the supplied composition.

`Sres_J_mol_K` uses the ideal-gas reference at the same T and density, matching
the supplied public reference table. `Sres_TP_J_mol_K` additionally provides
the ideal-gas reference at the same T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    pressure = _positive(P_Pa, "P_Pa")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xv = _composition(x, length(p.m))
    masses = _masses(molar_mass_g_mol, length(p.m))
    c = _context(T, xv, p)
    iso = _isotherm(c)
    roots = _density_roots(iso, pressure)
    eta = _choose_root(c, roots, ph)
    q = _chemical(c, eta, p)
    q.Z > 0 ||
        throw(ConvergenceError("selected state has nonpositive compressibility"))

    h = COMPLEX_STEP * max(T, 1.0)
    ct = _context(complex(T, h), xv, p)
    aT = imag(_kernel(ct, q.rho * ct.packing_volume).a) / h
    A = R * T * q.a
    H = R * T * (-T * aT + q.Z - 1)
    Srho = -R * (q.a + T * aT)
    STP = Srho + R * log(q.Z)
    lnphi = q.mu .- log(q.Z)
    G = R * T * (q.a + q.Z - 1 - log(q.Z))
    all(isfinite, (q.rho, q.Z, A, H, Srho, STP, G)) &&
        all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite thermodynamic state"))
    return (rho_mol_m3=q.rho,
            rho_mass_kg_m3=q.rho * sum(xv .* masses) / 1000,
            Z=q.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=Srho, Sres_TP_J_mol_K=STP,
            Gres_J_mol=G, lnphi=lnphi, mu_res_RT=q.mu,
            P_Pa=q.P, T_K=T, eta=eta, phase=ph,
            density_root_count=length(roots),
            pressure_residual_Pa=q.P - pressure, converged=true)
end

function _pure_parameters(p, i)
    return Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

# Pure saturation from the overlap of the vapor and liquid stable branches.
function _saturation(T, p)
    c = _context(T, [1.0], p)
    iso = _isotherm(c)
    length(iso.segments) >= 2 ||
        throw(ConvergenceError("no separate pure-fluid vapor and liquid branches"))
    vapor = first(iso.segments)
    liquid = last(iso.segments)
    low = max(0.0, vapor.plo, liquid.plo)
    high = min(vapor.phi, liquid.phi)
    high > low && high > 0 ||
        throw(ConvergenceError("pure-fluid branches have no positive-pressure overlap"))
    plo = low > 0 ? low * (1 + 1e-9) + high * 1e-12 : high * 1e-12
    phi = high * (1 - 1e-9)
    plo < phi ||
        throw(ConvergenceError("pure-fluid saturation interval is unresolved"))

    function residual(logp)
        pressure = exp(logp)
        roots = _density_roots(iso, pressure)
        length(roots) >= 2 || return NaN
        kl = _kernel(c, last(roots))
        kv = _kernel(c, first(roots))
        kl.Z > 0 && kv.Z > 0 || return NaN
        return (kl.a + kl.Z - 1 - log(kl.Z)) -
               (kv.a + kv.Z - 1 - log(kv.Z))
    end

    previous = nothing
    root = nothing
    for logp in range(log(plo), log(phi); length=100)
        f = residual(logp)
        isfinite(f) || continue
        if abs(f) <= 1e-10
            root = logp
            break
        end
        if previous !== nothing && signbit(f) != signbit(previous[2])
            root = _bisect(residual, previous[1], logp; ftol=1e-11)
            break
        end
        previous = (logp, f)
    end
    root === nothing &&
        throw(ConvergenceError("could not bracket a distinct pure-fluid saturation state"))
    pressure = exp(root)
    roots = _density_roots(iso, pressure)
    length(roots) >= 2 && abs(residual(root)) < 1e-8 ||
        throw(ConvergenceError("pure-fluid saturation did not converge"))
    rl = last(roots) / c.packing_volume
    rv = first(roots) / c.packing_volume
    rl > rv * 1.0001 ||
        throw(ConvergenceError("coexisting densities are indistinguishable near criticality"))
    return (P_Pa=pressure, rho_liquid_mol_m3=rl,
            rho_vapor_mol_m3=rv, converged=true)
end

function _binary_fraction(w)
    if w >= 0
        t = exp(-w)
        return [1 / (1 + t), t / (1 + t)]
    else
        t = exp(w)
        return [t / (1 + t), 1 / (1 + t)]
    end
end

function _softmax2(logweights)
    shift = maximum(logweights)
    weights = exp.(logweights .- shift)
    total = sum(weights)
    isfinite(total) && total > 0 || return nothing
    y = weights ./ total
    all(v -> v > 0, y) || return nothing
    return y
end

# Unknowns are log(eta_L), log(eta_V), log(y1/y2).
# Equality of log(rho*x_i)+mu_res_i/(RT) avoids taking logs of pressure
# in intermediate Newton iterates.
function _bubble_residual(u, T, x, p, cl)
    all(isfinite, u) || return nothing
    -700 < u[1] < log(ETA_MAX) || return nothing
    -700 < u[2] < log(ETA_MAX) || return nothing
    abs(u[3]) < 600 || return nothing
    el, ev = exp(u[1]), exp(u[2])
    y = _binary_fraction(u[3])
    cv = _context(T, y, p)
    ql = _chemical(cl, el, p)
    qv = _chemical(cv, ev, p)
    ql.rho > qv.rho * (1 + 1e-7) || return nothing
    ideal_vapor_pressure = R * T * qv.rho
    logrho = log(ql.rho / qv.rho)
    f = [(ql.P - qv.P) / ideal_vapor_pressure,
         logrho + log(x[1]) - log(y[1]) + ql.mu[1] - qv.mu[1],
         logrho + log(x[2]) - log(y[2]) + ql.mu[2] - qv.mu[2]]
    all(isfinite, f) || return nothing
    return (f=f, liquid=ql, vapor=qv, y=y, cv=cv, el=el, ev=ev)
end

function _finish_bubble(q, cl, T)
    pressure = (q.liquid.P + q.vapor.P) / 2
    pressure > 0 && isfinite(pressure) || return nothing
    q.liquid.Z > 0 && q.vapor.Z > 0 || return nothing
    q.liquid.rho > q.vapor.rho * 1.0001 || return nothing
    _pressure_derivative(cl, q.el) > 0 || return nothing
    _pressure_derivative(q.cv, q.ev) > 0 || return nothing
    abs(q.liquid.P - q.vapor.P) <= 1e-4 + 2e-8 * pressure || return nothing
    maximum(abs, q.f[2:3]) < 2e-8 || return nothing
    return (P_Pa=pressure, y_vapor=copy(q.y),
            rho_liquid_mol_m3=q.liquid.rho,
            rho_vapor_mol_m3=q.vapor.rho,
            lnphi_liquid=q.liquid.mu .- log(q.liquid.Z),
            lnphi_vapor=q.vapor.mu .- log(q.vapor.Z),
            T_K=T, equilibrium_residual=maximum(abs, q.f),
            converged=true)
end

function _bubble_newton(T, x, p, cl, eta_l, eta_v, y)
    all(v -> v > 0, y) || return nothing
    u = [log(eta_l), log(eta_v), log(y[1] / y[2])]
    q = _bubble_residual(u, T, x, p, cl)
    q === nothing && return nothing
    for iteration in 1:100
        score = maximum(abs, q.f)
        if score < 2e-9
            return _finish_bubble(q, cl, T)
        end
        jac = zeros(3, 3)
        step = 2e-5
        for j in 1:3
            up, down = copy(u), copy(u)
            up[j] += step
            down[j] -= step
            qp = _bubble_residual(up, T, x, p, cl)
            qm = _bubble_residual(down, T, x, p, cl)
            if qp !== nothing && qm !== nothing
                jac[:, j] = (qp.f - qm.f) / (2 * step)
            elseif qp !== nothing
                jac[:, j] = (qp.f - q.f) / step
            elseif qm !== nothing
                jac[:, j] = (q.f - qm.f) / step
            else
                return nothing
            end
        end
        all(isfinite, jac) || return nothing
        delta = try
            -(jac \ q.f)
        catch error
            if error isa SingularException || error isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, delta) || return nothing
        limiter = max(1.0, abs(delta[1]) / 1.5,
                      abs(delta[2]) / 1.5, abs(delta[3]) / 4)
        delta ./= limiter
        accepted = false
        scale = 1.0
        for backtrack in 1:28
            unew = u + scale * delta
            candidate = _bubble_residual(unew, T, x, p, cl)
            if candidate !== nothing
                newscore = maximum(abs, candidate.f)
                if newscore < score * (1 - 1e-4 * scale) || newscore < 2e-9
                    u, q = unew, candidate
                    accepted = true
                    break
                end
            end
            scale /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_seed(T, pressure, x, p, cl, iso_l, y_hint)
    roots_l = _density_roots(iso_l, pressure)
    isempty(roots_l) && return nothing
    el = last(roots_l)
    ql = _chemical(cl, el, p)
    ql.Z > 0 || return nothing
    y = if y_hint === nothing
        _softmax2(log.(x) + ql.mu .- log(ql.Z))
    else
        copy(y_hint)
    end
    y === nothing && return nothing
    cv = _context(T, y, p)
    iso_v = _isotherm(cv)
    roots_v = _density_roots(iso_v, pressure)
    isempty(roots_v) && return nothing
    ev = first(roots_v)
    if el / cl.packing_volume <= ev / cv.packing_volume * 1.001
        # Supply a distinct dilute initial vapor if branch selection has
        # collapsed to the liquid root. It must still pass the final checks.
        ev = min(pressure * cv.packing_volume / (R * T),
                 0.05 * el * cv.packing_volume / cl.packing_volume)
    end
    ev > 0 || return nothing
    return _bubble_newton(T, x, p, cl, el, ev, y)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point by matching pressure and both component
chemical potentials. Return pressure, normalized vapor composition, both molar
densities, and `converged`. Pure compositions use a pure saturation calculation.
A failed search raises `ConvergenceError`; a trivial identical-phase solution
is never reported as a bubble point.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    x = _composition(x_liquid, length(p.m))
    _masses(molar_mass_g_mol, length(p.m))
    active = findall(v -> v > 0, x)
    if length(active) == 1
        i = first(active)
        sat = _saturation(T, _pure_parameters(p, i))
        y = zeros(length(x))
        y[i] = 1.0
        return (P_Pa=sat.P_Pa, y_vapor=y,
                rho_liquid_mol_m3=sat.rho_liquid_mol_m3,
                rho_vapor_mol_m3=sat.rho_vapor_mol_m3, converged=true)
    end
    cl = _context(T, x, p)
    iso_l = _isotherm(cl)
    pressure_scale = R * T / cl.packing_volume

    # Pure saturation pressures provide initialization only, never the
    # reported mixture equilibrium. Supercritical components need no
    # critical-property database and are handled by the general seeds.
    pure_pressures = Float64[]
    for i in eachindex(x)
        sat = try
            _saturation(T, _pure_parameters(p, i))
        catch error
            error isa ConvergenceError || rethrow()
            nothing
        end
        push!(pure_pressures, sat === nothing ? NaN : sat.P_Pa)
    end

    seeds = Tuple{Float64, Union{Nothing, Vector{Float64}}}[]
    if all(isfinite, pure_pressures)
        ideal_p = sum(x .* pure_pressures)
        ideal_y = x .* pure_pressures ./ ideal_p
        push!(seeds, (ideal_p, ideal_y))
        push!(seeds, (ideal_p * 0.3, ideal_y))
        push!(seeds, (ideal_p * 3, ideal_y))
    end
    for pressure in pressure_scale .* exp.(range(log(1e-10), log(0.8); length=34))
        push!(seeds, (pressure, nothing))
    end
    for eta in iso_l.spinodals
        pressure = _pressure(cl, eta)
        if pressure > 0
            push!(seeds, (pressure * 1.05, nothing))
            push!(seeds, (pressure * 0.95, nothing))
        end
    end

    for (pressure, hint) in seeds
        result = try
            _bubble_seed(T, pressure, x, p, cl, iso_l, hint)
        catch error
            error isa ConvergenceError || rethrow()
            nothing
        end
        result !== nothing && return result
    end

    # Additional composition seeds address mixtures whose vapor is poorly
    # approximated by the ideal-vapor fugacity estimate.
    for factor in (1e-4, 1e-3, 0.01, 0.05, 0.15, 0.4)
        pressure = factor * pressure_scale
        for y in ([0.02, 0.98], [0.5, 0.5], [0.98, 0.02])
            result = try
                _bubble_seed(T, pressure, x, p, cl, iso_l, y)
            catch error
                error isa ConvergenceError || rethrow()
                nothing
            end
            result !== nothing && return result
        end
    end
    throw(ConvergenceError(
        "no distinct mechanically stable vapor-liquid bubble point converged; " *
        "the state may be outside the two-phase region or too close to criticality"))
end

end