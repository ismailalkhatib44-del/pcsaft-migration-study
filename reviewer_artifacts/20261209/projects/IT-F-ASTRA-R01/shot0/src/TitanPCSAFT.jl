module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0)) - 1.0e-8
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Index j represents power j-1.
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

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, name)
    (value isa AbstractVector || value isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    v = Float64.(collect(value))
    all(isfinite, v) || throw(ArgumentError("$name must be finite"))
    return v
end

function _parameters(x, m, sigma, epsilon, kij)
    z = _vector(x, "x")
    ms = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    es = _vector(epsilon, "epsilon_K")
    n = length(z)
    1 <= n <= 2 ||
        throw(ArgumentError("one or two components are supported"))
    length(ms) == n && length(ss) == n && length(es) == n ||
        throw(ArgumentError("component vectors must have the same length"))
    all(v -> v > 0.0, ms) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0.0, es) ||
        throw(ArgumentError("all segment energies must be positive"))
    all(v -> v >= 0.0, z) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(z)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    # Remove only floating-point normalization error at the public boundary.
    z ./= sx
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    K = Matrix{Float64}(kij)
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        K[i, i] = 0.0
        for j in (i + 1):n
            abs(K[i, j] - K[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (K[i, j] + K[j, i]) / 2.0
            K[i, j] = v
            K[j, i] = v
        end
    end
    return z, Parameters(ms, ss, es, K)
end

function _masses(masses, n)
    v = _vector(masses, "molar_mass_g_mol")
    length(v) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(t -> t > 0.0, v) ||
        throw(ArgumentError("molar masses must be positive"))
    return v
end

# Generic arithmetic deliberately permits complex perturbations in T and x.
# Composition is NOT normalized here: composition derivatives are unconstrained,
# at fixed T and total molar density, as required by Appendix A.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    q = ntuple(j -> sum(x[i] * p.m[i] * d[i]^(j - 1) for i in 1:n), 4)
    mb = q[1]
    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    ai = ntuple(j -> A0[j] + f1 * A1[j] + f2 * A2[j], 7)
    bi = ntuple(j -> B0[j] + f1 * B1[j] + f2 * B2[j], 7)
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j])
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        reduced_energy = eij / T
        s1 += weight * reduced_energy
        s2 += weight * reduced_energy^2
    end
    rho_scale = 6.0 / (pi * q[4] * NUMBER_DENSITY_FACTOR)
    return (x=x, m=p.m, d=d, q0=q[1], q1=q[2], q2=q[3], q3=q[4],
            mb=mb, ai=ai, bi=bi, s1=s1, s2=s2, rho_scale=rho_scale)
end

# A single kernel supplies reduced residual Helmholtz energy and analytic Z.
# Algebraic cancellation of density factors in A.6 makes eta=0 well defined.
function _core_eta(eta, c)
    u = 1.0 - eta
    t = eta / c.q3
    z2 = t * c.q2

    ahs = 3.0 * t * c.q1 * c.q2 / (c.q0 * u) +
          t * c.q2^3 / (c.q0 * c.q3 * u^2) +
          (c.q2^3 / (c.q0 * c.q3^2) - 1.0) * log1p(-eta)

    zhs = eta / u +
          3.0 * t * c.q1 * c.q2 / (c.q0 * u^2) +
          t^2 * c.q2^3 * (3.0 - eta) / (c.q0 * u^3)

    achain = zero(eta + c.mb)
    zchain = zero(eta + c.mb)
    for i in eachindex(c.x)
        h = c.d[i] / 2.0
        gm1 = eta / u + 3.0 * h * z2 / u^2 +
              2.0 * h^2 * z2^2 / u^3
        rhodg = eta / u^2 +
                h * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
                h^2 * (4.0 * z2^2 / u^3 + 6.0 * z2^2 * eta / u^4)
        weight = c.x[i] * (c.m[i] - 1.0)
        achain += weight * log1p(gm1)
        zchain += weight * rhodg / (1.0 + gm1)
    end
    ahc = c.mb * ahs - achain
    zhc = c.mb * zhs - zchain

    C1 = 1.0 / (1.0 +
         c.mb * (8.0 * eta - 2.0 * eta^2) / u^4 +
         (1.0 - c.mb) *
         (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (u^2 * (2.0 - eta)^2))
    C2 = -C1^2 * (
         c.mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
         (1.0 - c.mb) *
         (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (u^3 * (2.0 - eta)^3))

    I1 = c.ai[7]
    I2 = c.bi[7]
    D1 = 7.0 * c.ai[7]
    D2 = 7.0 * c.bi[7]
    for j in 6:-1:1
        I1 = I1 * eta + c.ai[j]
        I2 = I2 * eta + c.bi[j]
        D1 = D1 * eta + j * c.ai[j]
        D2 = D2 * eta + j * c.bi[j]
    end

    number_density = 6.0 * eta / (pi * c.q3)
    adisp = -2.0 * pi * number_density * I1 * c.s1 -
             pi * number_density * c.mb * C1 * I2 * c.s2
    zdisp = -2.0 * pi * number_density * D1 * c.s1 -
             pi * number_density * c.mb *
             (C1 * D2 + C2 * eta * I2) * c.s2

    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

function _core(T, rho, x, p)
    c = _prepare(T, x, p)
    return _core_eta(rho / c.rho_scale, c)
end

_pressure_eta(eta, c, T) = R * T * c.rho_scale * eta * _core_eta(eta, c).Z

function _slope_eta(eta, c, T)
    return imag(_pressure_eta(complex(eta, COMPLEX_STEP), c, T)) / COMPLEX_STEP
end

function _lnphi(T, rho, x, p, a, Z)
    Z > 0.0 || throw(DomainError(Z, "fugacity requires positive pressure"))
    n = length(x)
    if n == 1
        return [a + Z - 1.0 - log(Z)]
    end
    gradient = zeros(n)
    for k in 1:n
        xc = ComplexF64.(x)
        xc[k] += im * COMPLEX_STEP
        gradient[k] = imag(_core(T, rho, xc, p).a) / COMPLEX_STEP
    end
    correction = sum(x .* gradient)
    return [a + Z - 1.0 + gradient[k] - correction - log(Z) for k in 1:n]
end

function _bisect(f, a, b; ftol=0.0, maxiter=180)
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ErrorException("nonfinite value in root bracket"))
    abs(fa) <= ftol && return a
    abs(fb) <= ftol && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("root is not bracketed"))
    for _ in 1:maxiter
        mid = a + (b - a) / 2.0
        if mid == a || mid == b
            return abs(fa) < abs(fb) ? a : b
        end
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite value during root solve"))
        abs(fm) <= ftol && return mid
        if signbit(fa) != signbit(fm)
            b, fb = mid, fm
        else
            a, fa = mid, fm
        end
    end
    return abs(fa) < abs(fb) ? a : b
end

function _golden_minimum(f, a, b)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc, fd = f(c), f(d)
    for _ in 1:64
        if fc < fd
            b, d, fd = d, c, fc
            c = b - ratio * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + ratio * (b - a)
            fd = f(d)
        end
    end
    return fc < fd ? (c, fc) : (d, fd)
end

function _distinct_sorted(values; atol=1.0e-12)
    sort!(values)
    result = Float64[]
    for v in values
        if isempty(result) || abs(v - result[end]) > atol
            push!(result, v)
        end
    end
    return result
end

# Spinodals divide an isotherm into monotone intervals. Pressure roots are
# bracketed within those intervals, avoiding uncontrolled Newton branch changes.
function _isotherm(T, x, p)
    c = _prepare(T, x, p)
    grid = sort!(unique!(vcat(
        [0.0],
        exp.(range(log(1.0e-12), log(0.03); length=90)),
        collect(range(0.03, ETA_LIMIT; length=421)))))
    slope(t) = _slope_eta(t, c, T)
    ds = [slope(t) for t in grid]
    all(isfinite, ds) ||
        throw(ErrorException("EOS is nonfinite in the density search domain"))
    spins = Float64[]
    for i in 1:(length(grid) - 1)
        if ds[i] == 0.0
            push!(spins, grid[i])
        elseif ds[i + 1] == 0.0
            push!(spins, grid[i + 1])
        elseif signbit(ds[i]) != signbit(ds[i + 1])
            push!(spins, _bisect(slope, grid[i], grid[i + 1]))
        end
    end

    # Refine sampled extrema of dP/deta. This can resolve spinodal pairs
    # narrower than the original grid near a critical point.
    for i in 2:(length(grid) - 1)
        if 0.0 < ds[i] < min(ds[i - 1], ds[i + 1])
            tm, fm = _golden_minimum(slope, grid[i - 1], grid[i + 1])
            if fm < 0.0
                push!(spins, _bisect(slope, grid[i - 1], tm))
                push!(spins, _bisect(slope, tm, grid[i + 1]))
            end
        elseif max(ds[i - 1], ds[i + 1]) < ds[i] < 0.0
            tm, fm = _golden_minimum(t -> -slope(t), grid[i - 1], grid[i + 1])
            if fm < 0.0
                push!(spins, _bisect(slope, grid[i - 1], tm))
                push!(spins, _bisect(slope, tm, grid[i + 1]))
            end
        end
    end
    spins = _distinct_sorted([s for s in spins if 0.0 < s < ETA_LIMIT])
    bounds = vcat([0.0], spins, [ETA_LIMIT])
    return (T=T, x=x, c=c, bounds=bounds)
end

function _stable_intervals(iso)
    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(iso.bounds) - 1)
        a, b = iso.bounds[i], iso.bounds[i + 1]
        if _slope_eta((a + b) / 2.0, iso.c, iso.T) > 0.0
            push!(intervals, (a, b))
        end
    end
    return intervals
end

function _density_roots(iso, P)
    roots = Float64[]
    for (a, b) in _stable_intervals(iso)
        pa = _pressure_eta(a, iso.c, iso.T)
        pb = _pressure_eta(b, iso.c, iso.T)
        if pa <= P <= pb
            f(t) = _pressure_eta(t, iso.c, iso.T) - P
            eta = _bisect(f, a, b; ftol=2.0e-12 * P)
            pressure_error = abs(f(eta))
            if eta > 0.0 &&
               _slope_eta(eta, iso.c, iso.T) > 0.0 &&
               pressure_error <= max(5.0e-6, 2.0e-9 * P)
                push!(roots, eta)
            end
        end
    end
    return _distinct_sorted(roots; atol=1.0e-14)
end

function _at_pressure(iso, P, phase, p)
    roots = _density_roots(iso, P)
    isempty(roots) && return nothing
    index = phase == "liquid" ? length(roots) : 1
    if phase == "stable"
        best = Inf
        for i in eachindex(roots)
            v = _core_eta(roots[i], iso.c)
            if v.Z > 0.0
                g = v.a + v.Z - 1.0 - log(v.Z)
                if g < best
                    best, index = g, i
                end
            end
        end
    end
    eta = roots[index]
    v = _core_eta(eta, iso.c)
    v.Z > 0.0 || return nothing
    rho = eta * iso.c.rho_scale
    lp = _lnphi(iso.T, rho, iso.x, p, v.a, v.Z)
    all(isfinite, lp) && isfinite(v.a) && isfinite(v.Z) || return nothing
    return (rho=rho, eta=eta, a=v.a, Z=v.Z, lnphi=lp,
            pressure=_pressure_eta(eta, iso.c, iso.T),
            root_count=length(roots))
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Pressure is in Pa
and residual molar Helmholtz energy in J/mol. Zero density is supported as
the ideal-gas limit. A negative calculated pressure is returned as an EOS
value; this function does not impose phase equilibrium or mechanical stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    z, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    c = _prepare(T, z, p)
    eta = rho / c.rho_scale
    eta < ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction exceeds the supported physical domain"))
    v = _core_eta(eta, c)
    pressure = rho * R * T * v.Z
    ares = R * T * v.a
    ok = isfinite(pressure) && isfinite(v.Z) && isfinite(ares)
    return (P_Pa=pressure, Z=v.Z, Ares_J_mol=ares, eta=eta,
            converged=ok, message=ok ? "evaluated" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a mechanically stable homogeneous density root. `phase` is "vapor",
"liquid", or "stable": select the lowest density, highest density, or minimum
homogeneous Gibbs energy, respectively. If only one root exists, all three
selectors return it.

`Sres_J_mol_K` uses the same-T,same-density ideal-gas reference, matching the
supplied public table. `Sres_TP_J_mol_K` additionally includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    z, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(z))
    iso = _isotherm(T, z, p)
    s = _at_pressure(iso, P, phase, p)
    s === nothing &&
        return _state_failure(length(z), "no converged mechanically stable density root")
    aT = imag(_core(complex(T, COMPLEX_STEP), s.rho, z, p).a) / COMPLEX_STEP
    ares = R * T * s.a
    hres = R * T * (-T * aT + s.Z - 1.0)
    sres = -R * (s.a + T * aT)
    sres_tp = sres + R * log(s.Z)
    gres = R * T * (s.a + s.Z - 1.0 - log(s.Z))
    rho_mass = s.rho * sum(z .* masses) * 1.0e-3
    if !all(isfinite, (ares, hres, sres, sres_tp, gres, rho_mass))
        return _state_failure(length(z), "nonfinite thermodynamic derivative")
    end
    return (rho_mol_m3=s.rho, rho_kg_m3=rho_mass, Z=s.Z,
            Ares_J_mol=ares, Hres_J_mol=hres, Sres_J_mol_K=sres,
            Sres_TP_J_mol_K=sres_tp, Gres_J_mol=gres,
            lnphi=s.lnphi, mu_res_over_RT=s.lnphi .+ log(s.Z),
            eta=s.eta, P_calculated_Pa=s.pressure,
            density_root_count=s.root_count,
            converged=true, message="converged")
end

function _bubble_failure(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

_logsum2(a, b) = max(a, b) + log1p(exp(-abs(a - b)))

function _vapor_composition(v)
    if v >= 0.0
        t = exp(-v)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(v)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _pure_saturation(T, p)
    iso = _isotherm(T, [1.0], p)
    intervals = _stable_intervals(iso)
    length(intervals) >= 2 || return nothing
    lower = max(0.0, _pressure_eta(intervals[end][1], iso.c, T))
    upper = _pressure_eta(intervals[1][2], iso.c, T)
    upper > lower && upper > 0.0 || return nothing
    plo = lower > 0.0 ?
          lower + max(1.0e-7, 1.0e-9 * upper) :
          max(1.0e-12, 1.0e-14 * upper)
    phi = upper * (1.0 - 1.0e-10)
    plo < phi || return nothing

    function difference(u)
        P = exp(u)
        roots = _density_roots(iso, P)
        length(roots) >= 2 || return NaN
        vl = _core_eta(roots[end], iso.c)
        vv = _core_eta(roots[1], iso.c)
        vl.Z > 0.0 && vv.Z > 0.0 || return NaN
        return vl.a + vl.Z - log(vl.Z) - vv.a - vv.Z + log(vv.Z)
    end

    previous_u = NaN
    previous_f = NaN
    solution_u = NaN
    for u in range(log(plo), log(phi); length=120)
        f = difference(u)
        if isfinite(f)
            if abs(f) < 1.0e-10
                solution_u = u
                break
            elseif isfinite(previous_f) && signbit(f) != signbit(previous_f)
                solution_u = _bisect(difference, previous_u, u; ftol=1.0e-10)
                break
            end
            previous_u, previous_f = u, f
        else
            previous_u, previous_f = NaN, NaN
        end
    end
    isfinite(solution_u) || return nothing
    P = exp(solution_u)
    L = _at_pressure(iso, P, "liquid", p)
    V = _at_pressure(iso, P, "vapor", p)
    (L === nothing || V === nothing) && return nothing
    L.rho > V.rho * (1.0 + 1.0e-5) || return nothing
    residual = abs(L.lnphi[1] - V.lnphi[1])
    residual <= 1.0e-8 || return nothing
    return (P=P, rhoL=L.rho, rhoV=V.rho, residual=residual)
end

# Unknowns are log(P) and log(y1/y2). This enforces positive pressure and a
# normalized positive vapor composition throughout the nonlinear solve.
function _bubble_residual(u, v, T, x, p, liquid_iso)
    isfinite(u) && isfinite(v) && -700.0 < u < 700.0 && abs(v) < 700.0 ||
        return nothing
    P = exp(u)
    L = _at_pressure(liquid_iso, P, "liquid", p)
    L === nothing && return nothing
    y = _vapor_composition(v)
    vapor_iso = _isotherm(T, y, p)
    V = _at_pressure(vapor_iso, P, "vapor", p)
    V === nothing && return nothing
    # Exclude the identically equal, single-phase solution.
    L.rho > V.rho * (1.0 + 1.0e-5) || return nothing
    f = (log(x[1]) + L.lnphi[1] - log(y[1]) - V.lnphi[1],
         log(x[2]) + L.lnphi[2] - log(y[2]) - V.lnphi[2])
    all(isfinite, f) || return nothing
    return (F=f, P=P, y=y, L=L, V=V)
end

_residual_norm(r) = max(abs(r.F[1]), abs(r.F[2]))

function _bubble_column(u, v, column, current, T, x, p, liquid_iso)
    h = 2.0e-4
    for _ in 1:4
        du = column == 1 ? h : 0.0
        dv = column == 2 ? h : 0.0
        plus = _bubble_residual(u + du, v + dv, T, x, p, liquid_iso)
        minus = _bubble_residual(u - du, v - dv, T, x, p, liquid_iso)
        if plus !== nothing && minus !== nothing
            return ((plus.F[1] - minus.F[1]) / (2.0 * h),
                    (plus.F[2] - minus.F[2]) / (2.0 * h))
        elseif plus !== nothing
            return ((plus.F[1] - current.F[1]) / h,
                    (plus.F[2] - current.F[2]) / h)
        elseif minus !== nothing
            return ((current.F[1] - minus.F[1]) / h,
                    (current.F[2] - minus.F[2]) / h)
        end
        h *= 0.2
    end
    return nothing
end

function _newton_bubble(u, v, T, x, p, liquid_iso)
    current = _bubble_residual(u, v, T, x, p, liquid_iso)
    current === nothing && return nothing
    for iteration in 0:70
        residual = _residual_norm(current)
        if residual <= 2.0e-9
            return (state=current, iterations=iteration)
        end
        iteration == 70 && break
        col1 = _bubble_column(u, v, 1, current, T, x, p, liquid_iso)
        col2 = _bubble_column(u, v, 2, current, T, x, p, liquid_iso)
        newton_direction = nothing
        if col1 !== nothing && col2 !== nothing
            a, c = col1
            b, d = col2
            determinant = a * d - b * c
            if isfinite(determinant) &&
               abs(determinant) > 1.0e-12 * max(1.0, abs(a * d), abs(b * c))
                f1, f2 = current.F
                newton_direction = ((b * f2 - d * f1) / determinant,
                                    (c * f1 - a * f2) / determinant)
            end
        end

        # Fugacity successive substitution is a useful fallback direction.
        f1, f2 = current.F
        substitution = (
            _logsum2(log(current.y[1]) + f1, log(current.y[2]) + f2),
            f1 - f2)
        accepted = false
        for direction in (newton_direction, substitution)
            direction === nothing && continue
            all(isfinite, direction) || continue
            du, dv = direction
            scale = max(1.0, abs(du) / 1.5, abs(dv) / 3.0)
            du /= scale
            dv /= scale
            for backtrack in 0:12
                alpha = 2.0^(-backtrack)
                trial = _bubble_residual(u + alpha * du, v + alpha * dv,
                                         T, x, p, liquid_iso)
                if trial !== nothing &&
                   _residual_norm(trial) < residual * (1.0 - 1.0e-4 * alpha)
                    u += alpha * du
                    v += alpha * dv
                    current = trial
                    accepted = true
                    break
                end
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point, solving equality of both component fugacities.
Returns pressure in Pa, normalized vapor composition, and both molar densities.
Pure endpoints are solved as pure-fluid saturation problems. Failure, including
the absence of a resolved nontrivial two-phase solution, has converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    active = findall(t -> t > 0.0, x)
    if length(active) == 1
        i = active[1]
        pure = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
        result = _pure_saturation(T, pure)
        result === nothing &&
            return _bubble_failure(length(x), "no resolved pure-fluid coexistence")
        return (P_Pa=result.P, y_vapor=copy(x),
                rho_liquid_mol_m3=result.rhoL,
                rho_vapor_mol_m3=result.rhoV,
                max_log_fugacity_residual=result.residual,
                converged=true, message="converged pure endpoint")
    end

    liquid_iso = _isotherm(T, x, p)
    intervals = _stable_intervals(liquid_iso)
    isempty(intervals) &&
        return _bubble_failure(2, "no mechanically stable liquid branch")
    pmin = _pressure_eta(intervals[end][1], liquid_iso.c, T)
    pmax = _pressure_eta(intervals[end][2], liquid_iso.c, T)
    pmax > max(0.0, pmin) ||
        return _bubble_failure(2, "no positive-pressure liquid branch")

    lower_pressure = max(1.0e-10, pmin + max(1.0e-6, 1.0e-8 * abs(pmin)))
    upper_pressure = pmax * (1.0 - 1.0e-9)
    lower_pressure < upper_pressure ||
        return _bubble_failure(2, "empty liquid pressure search interval")
    pressure_scale = R * T * liquid_iso.c.rho_scale
    pref = max(1.0, 1.0e-4 * pressure_scale,
               pmin + max(1.0, 0.02 * abs(pmin)))
    pref = clamp(pref, lower_pressure, upper_pressure)
    Lref = _at_pressure(liquid_iso, pref, "liquid", p)
    Lref === nothing &&
        return _bubble_failure(2, "could not initialize liquid fugacities")

    lf1 = log(x[1]) + log(pref) + Lref.lnphi[1]
    lf2 = log(x[2]) + log(pref) + Lref.lnphi[2]
    predicted_u = _logsum2(lf1, lf2)
    predicted_v = clamp(lf1 - lf2, -600.0, 600.0)
    umin, umax = log(lower_pressure), log(upper_pressure)
    seeds = Tuple{Float64,Float64}[]
    for u in (predicted_u, (predicted_u + log(pref)) / 2.0,
              log(pref), predicted_u - 1.0, predicted_u - 2.0,
              predicted_u + 1.0, predicted_u - 4.0)
        push!(seeds, (clamp(u, umin, umax), predicted_v))
    end
    push!(seeds, (clamp(predicted_u, umin, umax), predicted_v + 1.0))
    push!(seeds, (clamp(predicted_u, umin, umax), predicted_v - 1.0))
    unique!(seeds)

    for (u, v) in seeds
        solution = _newton_bubble(u, v, T, x, p, liquid_iso)
        if solution !== nothing
            s = solution.state
            return (P_Pa=s.P, y_vapor=s.y,
                    rho_liquid_mol_m3=s.L.rho,
                    rho_vapor_mol_m3=s.V.rho,
                    max_log_fugacity_residual=_residual_norm(s),
                    iterations=solution.iterations,
                    converged=true, message="converged")
        end
    end
    return _bubble_failure(2,
        "no nontrivial bubble point converged; state may be outside coexistence or near criticality")
end

end