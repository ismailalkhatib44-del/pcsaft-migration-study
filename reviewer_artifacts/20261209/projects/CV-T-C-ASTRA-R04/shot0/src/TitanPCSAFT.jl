module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1.0e-10)
const DERIVATIVE_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1; ascending polynomial order.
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

function _scalar(value, name; allow_zero=false)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) || throw(ArgumentError("$name must be finite"))
    if allow_zero
        v >= 0 || throw(ArgumentError("$name must be nonnegative"))
    else
        v > 0 || throw(ArgumentError("$name must be positive"))
    end
    return v
end

function _vector(value, name)
    (value isa AbstractVector || value isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64[v for v in value]
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _prepare(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    all(length(v) == n for v in (mm, ss, ee)) ||
        throw(ArgumentError("component vectors must have the same length"))
    all(v -> v >= 0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (isfinite(sx) && abs(sx - 1) <= 1.0e-10) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(v -> v > 0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0, ee) ||
        throw(ArgumentError("segment energies must be nonnegative"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must be real"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = value
            kk[j, i] = value
        end
    end
    return xx, Parameters(mm, ss, ee, kk)
end

function _masses(mass, n)
    result = _vector(mass, "molar_mass_g_mol")
    length(result) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(v -> v > 0, result) ||
        throw(ArgumentError("molar masses must be positive"))
    return result
end

function _phase(phase)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    value = lowercase(string(phase))
    value in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return value
end

# This internal extension deliberately does not normalize x. Composition
# derivatives are taken at fixed molecular density with independent x_i.
# Complex arguments are supported for differentiation of the same equations.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    s0 = sum(x[i] * p.m[i] for i in 1:n)
    s1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    f1 = (s0 - 1) / s0
    f2 = f1 * (s0 - 2) / s0
    ai = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bi = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    e1 = zero(T + x[1])
    e2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        uij = sqrt(p.epsilon[i] * p.epsilon[j]) *
              (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        e1 += weight * uij
        e2 += weight * uij^2
    end
    packing = (pi / 6) * AVOGADRO * ANGSTROM3 * s3
    return (T=T, x=x, p=p, d=d, mbar=s0, s3=s3,
            s2over3=s2 / s3,
            lshape=s1 * s2 / (s0 * s3),
            qshape=s2^3 / (s0 * s3^2),
            ai=ai, bi=bi, e1=e1, e2=e2,
            packing=packing, prefactor=R * T / packing)
end

# Return the reduced residual Helmholtz energy and TOTAL compressibility.
# Moment ratios remove all divisions by density in the hard-sphere energy.
# This expression also has a regular, exact zero-density limit.
function _ateta(c, eta)
    t = 1 - eta
    z2 = eta * c.s2over3
    ahs = 3 * eta * c.lshape / t +
          eta * c.qshape / t^2 +
          (c.qshape - 1) * log1p(-eta)
    zhs = eta / t + 3 * eta * c.lshape / t^2 +
          eta^2 * (3 - eta) * c.qshape / t^3
    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        u = c.d[i] / 2
        gm1 = eta / t + u * 3 * z2 / t^2 +
              u^2 * 2 * z2^2 / t^3
        g = 1 + gm1
        rho_dg = eta / t^2 +
                 u * (3 * z2 / t^2 + 6 * z2 * eta / t^3) +
                 u^2 * (4 * z2^2 / t^3 + 6 * z2^2 * eta / t^4)
        chain = c.x[i] * (c.p.m[i] - 1)
        ahc -= chain * log1p(gm1)
        zhc -= chain * rho_dg / g
    end

    i1 = c.ai[7]
    i2 = c.bi[7]
    di1 = 7 * c.ai[7]
    di2 = 7 * c.bi[7]
    for j in 6:-1:1
        i1 = i1 * eta + c.ai[j]
        i2 = i2 * eta + c.bi[j]
        di1 = di1 * eta + j * c.ai[j]
        di2 = di2 * eta + j * c.bi[j]
    end

    c1 = 1 / (1 + c.mbar * (8 * eta - 2 * eta^2) / t^4 +
              (1 - c.mbar) *
              (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
              (t^2 * (2 - eta)^2))
    c2 = -c1^2 *
         (c.mbar * (-4 * eta^2 + 20 * eta + 8) / t^5 +
          (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          (t^3 * (2 - eta)^3))
    number_density_A3 = 6 * eta / (pi * c.s3)
    adisp = -2 * pi * number_density_A3 * i1 * c.e1 -
            pi * number_density_A3 * c.mbar * c1 * i2 * c.e2
    zdisp = -2 * pi * number_density_A3 * di1 * c.e1 -
            pi * number_density_A3 * c.mbar *
            (c1 * di2 + c2 * eta * i2) * c.e2
    return (a=ahc + adisp, Z=1 + zhc + zdisp)
end

_pressure(c, eta) = c.prefactor * eta * _ateta(c, eta).Z

function _slope(c, eta)
    h = DERIVATIVE_STEP
    return imag(_pressure(c, complex(eta, h))) / h
end

function _chemical(c, eta)
    value = _ateta(c, eta)
    n = length(c.x)
    if n == 1
        return (a=value.a, Z=value.Z, mu=[value.a + value.Z - 1])
    end
    rho = eta / c.packing
    ax = zeros(n)
    for i in 1:n
        xc = ComplexF64.(c.x)
        xc[i] += complex(0.0, DERIVATIVE_STEP)
        cc = _context(c.T, xc, c.p)
        ax[i] = imag(_ateta(cc, rho * cc.packing).a) / DERIVATIVE_STEP
    end
    weighted = sum(c.x .* ax)
    mu = [value.a + value.Z - 1 + ax[i] - weighted for i in 1:n]
    return (a=value.a, Z=value.Z, mu=mu)
end

function _bisect(f, left, right; ftol=0.0, maxiter=180)
    a, b = Float64(left), Float64(right)
    fa, fb = f(a), f(b)
    (isfinite(fa) && isfinite(fb)) ||
        throw(ErrorException("nonfinite value in a root bracket"))
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("root is not bracketed"))
    best = abs(fa) < abs(fb) ? a : b
    bestf = min(abs(fa), abs(fb))
    for _ in 1:maxiter
        mid = a + (b - a) / 2
        (mid == a || mid == b) && return best
        fm = f(mid)
        isfinite(fm) ||
            throw(ErrorException("nonfinite value during root refinement"))
        if abs(fm) < bestf
            best, bestf = mid, abs(fm)
        end
        abs(fm) <= ftol && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
        if b - a <= 16 * eps(Float64) *
                     max(abs(a), abs(b), 1.0e-300)
            return best
        end
    end
    return best
end

# Locate spinodals, then solve pressure only on increasing branches.
# The logarithmic portion resolves dilute branches for long chains.
function _turning_points(c)
    grid = [0.0;
            exp.(range(log(1.0e-12), log(0.02); length=160));
            collect(range(0.0002, ETA_MAX; length=1000))]
    sort!(grid)
    unique!(grid)
    turns = Float64[]
    previous_eta = grid[1]
    previous_slope = _slope(c, previous_eta)
    for eta in grid[2:end]
        slope = _slope(c, eta)
        (isfinite(slope) && isfinite(previous_slope)) ||
            throw(ErrorException("isotherm contains nonfinite derivatives"))
        if slope == 0
            push!(turns, eta)
        elseif previous_slope != 0 &&
               signbit(slope) != signbit(previous_slope)
            push!(turns, _bisect(e -> _slope(c, e), previous_eta, eta))
        end
        previous_eta, previous_slope = eta, slope
    end
    sort!(turns)
    result = Float64[]
    for eta in turns
        if isempty(result) ||
           abs(eta - result[end]) > 1.0e-10 * max(eta, 1.0e-12)
            push!(result, eta)
        end
    end
    return result
end

function _density_roots(c, P; turns=nothing)
    stationary = turns === nothing ? _turning_points(c) : turns
    edges = [0.0; stationary; ETA_MAX]
    roots = Float64[]
    for j in 1:(length(edges) - 1)
        lo, hi = edges[j], edges[j + 1]
        _slope(c, (lo + hi) / 2) > 0 || continue
        fl = _pressure(c, lo) - P
        fh = _pressure(c, hi) - P
        (isfinite(fl) && isfinite(fh)) || continue
        if fl != 0 && fh != 0 && signbit(fl) == signbit(fh)
            continue
        end
        if lo == 0
            trial = min(hi, max(2 * P / c.prefactor, 1.0e-300))
            if _pressure(c, trial) >= P
                hi = trial
                fh = _pressure(c, hi) - P
            end
        end
        eta = if fl == 0
            lo
        elseif fh == 0
            hi
        else
            _bisect(e -> _pressure(c, e) - P, lo, hi; ftol=1.0e-12 * P)
        end
        if eta > 0 && _slope(c, eta) > 0
            if isempty(roots) ||
               abs(eta - roots[end]) > 1.0e-9 * max(eta, roots[end])
                push!(roots, eta)
            end
        end
    end
    return roots
end

function _pressure_ok(c, eta, P)
    tolerance = 1.0e-8 * P +
                256 * eps(Float64) * abs(c.prefactor * eta)
    return abs(_pressure(c, eta) - P) <= tolerance
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at specified molar density. Returns pressure
in Pa, total Z, residual molar Helmholtz energy in J/mol, and convergence.
Zero density is permitted. Negative computed pressure is retained: a
fixed-density calculation does not assert phase or mechanical stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _scalar(T_K, "T_K")
    rho = _scalar(rho_mol_m3, "rho_mol_m3"; allow_zero=true)
    xx, p = _prepare(x, m, sigma_A, epsilon_K, kij)
    c = _context(T, xx, p)
    eta = rho * c.packing
    (isfinite(eta) && 0 <= eta < ETA_MAX) ||
        throw(DomainError(eta, "packing fraction exceeds the supported fluid domain"))
    value = _ateta(c, eta)
    P = rho * R * T * value.Z
    A = R * T * value.a
    ok = all(isfinite, (P, value.Z, A))
    return (P_Pa=P, Z=value.Z, Ares_J_mol=A,
            eta=eta, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density ("vapor"), highest-density ("liquid"), or
minimum-Gibbs-energy ("stable") mechanically stable homogeneous root.

Sres_J_mol_K uses the fixed-T,density residual convention of the supplied
public reference table. Sres_PT_J_mol_K additionally supplies the residual
relative to ideal gas at the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _scalar(T_K, "T_K")
    P = _scalar(P_Pa, "P_Pa")
    xx, p = _prepare(x, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(xx))
    choice = _phase(phase)
    c = _context(T, xx, p)
    roots = _density_roots(c, P)
    filter!(e -> _ateta(c, e).Z > 0 && _pressure_ok(c, e, P), roots)
    isempty(roots) &&
        throw(ErrorException("no resolved mechanically stable pressure root"))
    index = if choice == "vapor"
        1
    elseif choice == "liquid"
        length(roots)
    else
        gibbs = map(roots) do e
            value = _ateta(c, e)
            value.a + value.Z - 1 - log(value.Z)
        end
        argmin(gibbs)
    end
    eta = roots[index]
    rho = eta / c.packing
    value = _chemical(c, eta)
    ct = _context(complex(T, DERIVATIVE_STEP), xx, p)
    aT = imag(_ateta(ct, rho * ct.packing).a) / DERIVATIVE_STEP
    A = R * T * value.a
    H = R * T * (-T * aT + value.Z - 1)
    Srho = -R * (value.a + T * aT)
    Spt = Srho + R * log(value.Z)
    G = R * T * (value.a + value.Z - 1 - log(value.Z))
    lnphi = value.mu .- log(value.Z)
    ok = all(isfinite, (rho, value.Z, A, H, Srho, Spt, G)) &&
         all(isfinite, lnphi) && _pressure_ok(c, eta, P)
    return (T_K=T, P_Pa=P, rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xx .* mass) / 1000,
            Z=value.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=Srho, Sres_PT_J_mol_K=Spt,
            Gres_J_mol=G, lnphi=lnphi, mu_res_over_RT=value.mu,
            eta=eta, phase=choice,
            density_roots_mol_m3=roots ./ c.packing,
            pressure_residual_Pa=_pressure(c, eta) - P,
            converged=ok)
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

# Stable logistic representation keeps both mole fractions nonzero even
# when one is too small to be represented by subtracting the other from one.
function _binary_composition(q)
    if q >= 0
        e = exp(-q)
        return [1 / (1 + e), e / (1 + e)]
    else
        e = exp(q)
        return [e / (1 + e), 1 / (1 + e)]
    end
end

function _bubble_values(cL, x, u)
    all(isfinite, u) || return nothing
    (u[1] < log(ETA_MAX) && u[2] < log(ETA_MAX) &&
     u[1] > -690 && u[2] > -690 && abs(u[3]) < 690) ||
        return nothing
    etaL, etaV = exp(u[1]), exp(u[2])
    y = _binary_composition(u[3])
    cV = _context(cL.T, y, cL.p)
    rhoL, rhoV = etaL / cL.packing, etaV / cV.packing
    L, V = _chemical(cL, etaL), _chemical(cV, etaV)
    ratio = rhoV / rhoL
    log_density_ratio = log(rhoL) - log(rhoV)
    f = [(L.Z - ratio * V.Z) / max(ratio, 1.0e-8),
         log(x[1]) - log(y[1]) + log_density_ratio + L.mu[1] - V.mu[1],
         log(x[2]) - log(y[2]) + log_density_ratio + L.mu[2] - V.mu[2]]
    all(isfinite, f) || return nothing
    return (f=f, etaL=etaL, etaV=etaV, rhoL=rhoL, rhoV=rhoV,
            y=y, cV=cV, L=L, V=V,
            PL=rhoL * R * cL.T * L.Z,
            PV=rhoV * R * cL.T * V.Z)
end

function _bubble_candidate(cL, x, u, iterations)
    v = _bubble_values(cL, x, u)
    v === nothing && return nothing
    maximum(abs.(v.f)) <= 2.0e-8 || return nothing
    v.etaL > 1.001 * v.etaV || return nothing
    (v.PL > 0 && v.PV > 0) || return nothing
    abs(v.PL - v.PV) <= 1.0e-7 * max(v.PL, v.PV) || return nothing
    (_slope(cL, v.etaL) > 0 && _slope(v.cV, v.etaV) > 0) ||
        return nothing
    P = (v.PL + v.PV) / 2
    rootsL = _density_roots(cL, P)
    rootsV = _density_roots(v.cV, P)
    (isempty(rootsL) || isempty(rootsV)) && return nothing
    etaL, etaV = rootsL[end], rootsV[1]
    abs(etaL - v.etaL) <= 2.0e-5 * v.etaL || return nothing
    abs(etaV - v.etaV) <= 2.0e-5 * v.etaV || return nothing
    etaL > 1.001 * etaV || return nothing
    L, V = _chemical(cL, etaL), _chemical(v.cV, etaV)
    (L.Z > 0 && V.Z > 0) || return nothing
    lnphiL, lnphiV = L.mu .- log(L.Z), V.mu .- log(V.Z)
    residual = maximum(abs.(log.(x) .+ lnphiL .-
                            log.(v.y) .- lnphiV))
    residual <= 3.0e-7 || return nothing
    (_pressure_ok(cL, etaL, P) && _pressure_ok(v.cV, etaV, P)) ||
        return nothing
    return (P_Pa=P, y_vapor=v.y,
            rho_liquid_mol_m3=etaL / cL.packing,
            rho_vapor_mol_m3=etaV / v.cV.packing,
            lnphi_liquid=lnphiL, lnphi_vapor=lnphiV,
            equilibrium_residual=residual,
            iterations=iterations, converged=true)
end

# Unknowns: log liquid packing fraction, log vapor packing fraction,
# and vapor log(y1/y2). Equality of chemical potentials is written using
# log(rho*x)+mu_res/RT, so intermediate negative pressures cause no log(Z).
function _newton_bubble(cL, x, initial)
    u = copy(initial)
    for iteration in 1:90
        v = _bubble_values(cL, x, u)
        v === nothing && return nothing
        v.etaL > (1 + 1.0e-5) * v.etaV || return nothing
        f = v.f
        merit = maximum(abs.(f))
        if merit < 5.0e-10
            return _bubble_candidate(cL, x, u, iteration)
        end
        J = zeros(3, 3)
        h = 2.0e-5
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            vp, vm = _bubble_values(cL, x, up), _bubble_values(cL, x, um)
            (vp === nothing || vm === nothing) && return nothing
            J[:, j] .= (vp.f .- vm.f) ./ (2 * h)
        end
        step = try
            -(J \ f)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        scale = max(1.0, abs(step[1]) / 0.5,
                    abs(step[2]) / 1.5, abs(step[3]) / 3)
        step ./= scale
        accepted = false
        damping = 1.0
        for _ in 1:25
            trial = u .+ damping .* step
            vt = _bubble_values(cL, x, trial)
            if vt !== nothing &&
               vt.etaL > (1 + 1.0e-5) * vt.etaV &&
               maximum(abs.(vt.f)) < merit * (1 - 1.0e-4 * damping)
                u = trial
                accepted = true
                break
            end
            damping /= 2
        end
        if !accepted
            return _bubble_candidate(cL, x, u, iteration)
        end
    end
    return _bubble_candidate(cL, x, u, 90)
end

function _pure_saturation(T, p, component)
    i = component
    pure = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
    c = _context(T, [1.0], pure)
    turns = _turning_points(c)
    length(turns) >= 2 || return nothing
    upper = _pressure(c, turns[1])
    lower = max(0.0, _pressure(c, turns[end]))
    (isfinite(upper) && upper > lower) || return nothing
    span = upper - lower
    pmin = lower > 0 ? lower + 1.0e-9 * span : upper * exp(-70.0)
    pmax = upper - 1.0e-9 * span
    (pmin > 0 && pmax > pmin) || return nothing

    function difference(logP)
        P = exp(logP)
        roots = _density_roots(c, P; turns=turns)
        length(roots) >= 2 || return NaN
        eV, eL = roots[1], roots[end]
        V, L = _ateta(c, eV), _ateta(c, eL)
        # log(rho_L/rho_V) avoids subtracting log Z at nearly zero pressure.
        return log(eL / eV) + L.a + L.Z - V.a - V.Z
    end

    previous_logP = log(pmin)
    previous_f = difference(previous_logP)
    bracket = nothing
    for logP in range(log(pmin), log(pmax); length=90)
        f = difference(logP)
        if isfinite(f) && isfinite(previous_f) &&
           (f == 0 || previous_f == 0 || signbit(f) != signbit(previous_f))
            bracket = (previous_logP, logP)
            break
        end
        previous_logP, previous_f = logP, f
    end
    bracket === nothing && return nothing
    logP = bracket[1] == bracket[2] ? bracket[1] :
           _bisect(difference, bracket[1], bracket[2]; ftol=2.0e-11)
    P = exp(logP)
    roots = _density_roots(c, P; turns=turns)
    length(roots) >= 2 || return nothing
    eV, eL = roots[1], roots[end]
    eL > 1.001 * eV || return nothing
    (_pressure_ok(c, eL, P) && _pressure_ok(c, eV, P)) || return nothing
    abs(difference(logP)) < 1.0e-8 || return nothing
    return (P=P, rhoL=eL / c.packing, rhoV=eV / c.packing)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point. Explicitly enforces equal pressures and
component fugacities, positive mechanical slopes, and separate liquid and
vapor branches. Pure-composition endpoints use pure-fluid saturation.
Failure, including unresolved critical coalescence, returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _scalar(T_K, "T_K")
    x, p = _prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _masses(molar_mass_g_mol, 2)
    if x[1] == 0 || x[2] == 0
        active = x[1] == 0 ? 2 : 1
        sat = _pure_saturation(T, p, active)
        sat === nothing &&
            return _bubble_failure("no resolved subcritical pure-fluid saturation")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhoL,
                rho_vapor_mol_m3=sat.rhoV, converged=true)
    end

    cL = _context(T, x, p)
    turns = _turning_points(cL)
    seed_pressure = max(1.0e-6, 1.0e-8 * cL.prefactor)
    initial_roots = _density_roots(cL, seed_pressure; turns=turns)
    liquid_seeds = Float64[]
    if !isempty(initial_roots) && initial_roots[end] > 0.12
        push!(liquid_seeds, initial_roots[end])
    end
    append!(liquid_seeds, [0.45, 0.35, 0.25, 0.55, 0.18, 0.62])
    unique!(liquid_seeds)

    # Ideal-vapor estimates from each trial liquid's chemical potentials
    # provide parameter-based pressure and composition starting points.
    for etaL in liquid_seeds
        L = _chemical(cL, etaL)
        rhoL = etaL / cL.packing
        q = log.(x) .+ log(rhoL) .+ L.mu
        all(isfinite, q) || continue
        qmax = maximum(q)
        log_rhoV = qmax + log(sum(exp.(q .- qmax)))
        logit = clamp(q[1] - q[2], -600.0, 600.0)
        y = _binary_composition(logit)
        cV = _context(T, y, p)
        log_etaV = clamp(log_rhoV + log(cV.packing),
                         -650.0, log(min(0.12, 0.6 * etaL)))
        for factor in (1.0, 0.2, 3.0)
            lv = min(log_etaV + log(factor), log(0.7 * etaL))
            result = _newton_bubble(cL, x, [log(etaL), lv, logit])
            result !== nothing && return result
        end
    end

    # Deterministic alternative starts cover enrichment of either species.
    for etaL in (0.30, 0.50), etaV in (0.005, 0.08),
        y1 in (x[1], 0.03, 0.30, 0.70, 0.97)
        initial = [log(etaL), log(etaV), log(y1) - log1p(-y1)]
        result = _newton_bubble(cL, x, initial)
        result !== nothing && return result
    end
    return _bubble_failure(
        "no distinct mechanically stable bubble point resolved by the bounded search")
end

end