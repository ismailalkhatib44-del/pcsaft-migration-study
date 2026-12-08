module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1e-30
const ETA_MAX = 1.0 - 1e-9
const COMPLEX_STEP = 1e-20

"""
A numerical calculation failed or the requested coexistence state was not found.
Invalid input instead raises ArgumentError or DomainError.
"""
struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, err::ConvergenceError) = print(io, err.message)

# Gross and Sadowski (2001), Table 1, as supplied in the Titan source.
# Each row contains the three chain-length coefficients for one power of eta.
const A_COEFFICIENTS = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const B_COEFFICIENTS = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$name must be finite"))
    return w
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return v
end

function _composition(x, n)
    y = _vector(x, "composition")
    length(y) == n || throw(ArgumentError("composition has the wrong length"))
    all(t -> 0 <= t <= 1, y) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    s = sum(y)
    s > 0 && abs(s - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    return y ./ s
end

function _inputs(x, m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter vectors must have equal lengths"))
    all(t -> t > 0, mm) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t >= 0, ee) || throw(ArgumentError("epsilon_K must be nonnegative"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be n by n"))
    all(t -> t isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return _composition(x, n), Parameters(mm, ss, ee, kk)
end

function _masses(masses, n)
    w = _vector(masses, "molar_mass_g_mol")
    length(w) == n || throw(ArgumentError("molar masses have the wrong length"))
    all(t -> t > 0, w) || throw(ArgumentError("molar masses must be positive"))
    return w
end

# This kernel deliberately permits complex T or independent complex x entries.
# Its analytic extension is used for derivatives, without renormalizing the
# perturbed composition and without differentiating a density root.
function _kernel(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    q0 = sum(x[i] * p.m[i] for i in 1:n)
    q1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    q2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    q3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    f1 = (q0 - 1) / q0
    f2 = f1 * (q0 - 2) / q0
    aa = ntuple(i -> A_COEFFICIENTS[i][1] +
                     f1 * A_COEFFICIENTS[i][2] +
                     f2 * A_COEFFICIENTS[i][3], 7)
    bb = ntuple(i -> B_COEFFICIENTS[i][1] +
                     f1 * B_COEFFICIENTS[i][2] +
                     f2 * B_COEFFICIENTS[i][3], 7)
    s1 = zero(q0 / T)
    s2 = zero(q0 / T)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += weight * eij
        s2 += weight * eij^2
    end
    return (x=x, m=p.m, d=d, q0=q0, q1=q1, q2=q2, q3=q3,
            aa=aa, bb=bb, s1=s1, s2=s2,
            vfac=(pi / 6) * NUMBER_DENSITY_FACTOR * q3)
end

# a = Ares/(R*T). The hard-sphere expression is algebraically rearranged
# using density-independent moments, giving a regular zero-density limit.
function _terms(eta, c)
    u = 1 - eta
    r12 = c.q1 * c.q2 / (c.q0 * c.q3)
    r23 = c.q2^3 / (c.q0 * c.q3^2)
    ahs = 3 * eta * r12 / u + eta * r23 / u^2 +
          (r23 - 1) * log1p(-eta)
    zhs = eta / u + 3 * eta * r12 / u^2 +
          (3 - eta) * eta^2 * r23 / u^3

    zeta2 = eta * c.q2 / c.q3
    chain_a = zero(eta + c.q0)
    chain_z = zero(eta + c.q0)
    for i in eachindex(c.x)
        h = c.d[i] / 2
        gm1 = eta / u + 3 * h * zeta2 / u^2 +
              2 * h^2 * zeta2^2 / u^3
        rho_dg = eta / u^2 +
                 h * (3 * zeta2 / u^2 + 6 * zeta2 * eta / u^3) +
                 h^2 * (4 * zeta2^2 / u^3 + 6 * zeta2^2 * eta / u^4)
        w = c.x[i] * (c.m[i] - 1)
        chain_a += w * log1p(gm1)
        chain_z += w * rho_dg / (1 + gm1)
    end
    ahc = c.q0 * ahs - chain_a
    zhc = c.q0 * zhs - chain_z

    C1 = 1 / (1 + c.q0 * (8 * eta - 2 * eta^2) / u^4 +
              (1 - c.q0) *
              (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
              (u^2 * (2 - eta)^2))
    C2 = -C1^2 *
         (c.q0 * (-4 * eta^2 + 20 * eta + 8) / u^5 +
          (1 - c.q0) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          (u^3 * (2 - eta)^3))

    I1 = zero(eta + c.q0)
    I2 = zero(eta + c.q0)
    D1 = zero(eta + c.q0)
    D2 = zero(eta + c.q0)
    power = one(eta)
    for j in 1:7
        I1 += c.aa[j] * power
        I2 += c.bb[j] * power
        D1 += j * c.aa[j] * power
        D2 += j * c.bb[j] * power
        power *= eta
    end
    number_density = 6 * eta / (pi * c.q3)
    adisp = -2 * pi * number_density * I1 * c.s1 -
            pi * number_density * c.q0 * C1 * I2 * c.s2
    zdisp = -2 * pi * number_density * D1 * c.s1 -
            pi * number_density * c.q0 * (C1 * D2 + C2 * eta * I2) * c.s2
    return (a=ahc + adisp, Z=1 + zhc + zdisp)
end

function _check_eta(eta)
    isfinite(eta) && 0 <= eta < 1 ||
        throw(DomainError(eta, "packing fraction must lie in [0,1)"))
end

function _pressure_eta(eta, c, T)
    return R * T * eta / c.vfac * _terms(eta, c).Z
end

# dP/drho divided by R*T. No finite difference subtraction is involved.
function _slope(eta, c)
    z = _terms(eta, c).Z
    dz = imag(_terms(complex(eta, COMPLEX_STEP), c).Z) / COMPLEX_STEP
    return z + eta * dz
end

# Bracketed scalar solve. The best point is returned if floating-point
# resolution is exhausted; callers independently check their physical residual.
function _bisect(f, lo::Float64, hi::Float64; ftol=1e-12, maxiter=200)
    flo, fhi = f(lo), f(hi)
    isfinite(flo) && isfinite(fhi) ||
        throw(ConvergenceError("nonfinite scalar bracket"))
    abs(flo) <= ftol && return lo
    abs(fhi) <= ftol && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ConvergenceError("scalar root is not bracketed"))
    best, fbest = abs(flo) < abs(fhi) ? (lo, flo) : (hi, fhi)
    for iteration in 1:maxiter
        mid = lo + (hi - lo) / 2
        (mid == lo || mid == hi) && break
        fm = f(mid)
        isfinite(fm) || throw(ConvergenceError("nonfinite scalar residual"))
        if abs(fm) < abs(fbest)
            best, fbest = mid, fm
        end
        abs(fm) <= ftol && return mid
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
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa, fb = f(a), f(b)
    for iteration in 1:65
        if fa < fb
            hi, b, fb = b, a, fa
            a = hi - ratio * (hi - lo)
            fa = f(a)
        else
            lo, a, fa = a, b, fb
            b = lo + ratio * (hi - lo)
            fb = f(b)
        end
    end
    return fa < fb ? a : b
end

function _deduplicate(values)
    sort!(values)
    result = Float64[]
    for v in values
        if isempty(result) || abs(v - result[end]) >
                              1e-10 * max(abs(v), abs(result[end]), 1e-12)
            push!(result, v)
        end
    end
    return result
end

# Locate mechanical spinodals before pressure inversion. Local refinement
# of positive slope minima also resolves narrow near-critical unstable regions.
function _isotherm(T, x, p)
    c = _kernel(T, x, p)
    grid = vcat([0.0],
                exp.(range(log(1e-10), log(0.01), length=75)),
                collect(range(0.01, 0.9, length=601)),
                1 .- 10.0 .^ collect(range(-1.0, -9.0, length=65)),
                [ETA_MAX])
    grid = sort!(unique!(grid))
    slopes = [_slope(e, c) for e in grid]
    all(isfinite, slopes) ||
        throw(ConvergenceError("nonfinite isotherm; check the component parameters"))
    f(e) = _slope(e, c)
    spin = Float64[]
    for i in 1:(length(grid) - 1)
        if slopes[i] == 0
            push!(spin, grid[i])
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(spin, _bisect(f, grid[i], grid[i + 1]; ftol=1e-13))
        end
    end
    for i in 2:(length(grid) - 1)
        if 0 < slopes[i] < 0.5 &&
           slopes[i - 1] > slopes[i] && slopes[i + 1] > slopes[i]
            em = _golden_minimum(f, grid[i - 1], grid[i + 1])
            if f(em) < -1e-12
                push!(spin, _bisect(f, grid[i - 1], em; ftol=1e-13))
                push!(spin, _bisect(f, em, grid[i + 1]; ftol=1e-13))
            end
        end
    end
    spin = _deduplicate(spin)
    bounds = _deduplicate(vcat([0.0], spin, [ETA_MAX]))
    segments = Tuple{Float64,Float64}[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        if f((lo + hi) / 2) > 0
            push!(segments, (lo, hi))
        end
    end
    return (T=T, c=c, spin=spin, segments=segments)
end

function _density_roots(iso, P)
    f(e) = _pressure_eta(e, iso.c, iso.T) - P
    roots = Float64[]
    for (lo, hi) in iso.segments
        fl, fh = f(lo), f(hi)
        isfinite(fl) && isfinite(fh) || continue
        fl <= 0 && fh >= 0 || continue
        eta = _bisect(f, lo, hi; ftol=2e-12 * P)
        residual = f(eta)
        if eta > 0 && isfinite(residual) &&
           abs(residual) <= max(2e-5, 2e-9 * P) &&
           _slope(eta, iso.c) >= -1e-8
            push!(roots, eta)
        end
    end
    return _deduplicate(roots)
end

function _chemical_potential(T, rho, x, p, c, terms)
    n = length(x)
    base = terms.a + terms.Z - 1
    n == 1 && return [Float64(base)]
    ax = zeros(n)
    for k in 1:n
        xc = ComplexF64.(x)
        xc[k] += im * COMPLEX_STEP
        cc = _kernel(T, xc, p)
        ax[k] = imag(_terms(rho * cc.vfac, cc).a) / COMPLEX_STEP
    end
    return ax .+ (base - dot(x, ax))
end

function _properties(T, rho, x, p, masses, c)
    eta = rho * c.vfac
    q = _terms(eta, c)
    q.Z > 0 || throw(ConvergenceError("fugacity requires positive pressure"))
    mu = _chemical_potential(T, rho, x, p, c, q)
    hT = COMPLEX_STEP * T
    ct = _kernel(complex(T, hT), x, p)
    aT = imag(_terms(rho * ct.vfac, ct).a) / hT
    A = R * T * q.a
    H = R * T * (q.Z - 1 - T * aT)
    S = -R * (q.a + T * aT)
    lnphi = mu .- log(q.Z)
    all(isfinite, (A, H, S, q.Z, rho)) && all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite thermodynamic properties"))
    return (rho_mol_m3=rho,
            rho_kg_m3=rho * dot(x, masses) / 1000,
            Z=q.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_at_P_J_mol_K=S + R * log(q.Z),
            lnphi=lnphi, mu_res_RT=mu, eta=eta)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Density may be zero,
where the analytic dilute limit is returned. Negative homogeneous pressures
can occur inside an unstable or stretched-fluid region and are returned.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _kernel(T, xx, p)
    eta = rho * c.vfac
    _check_eta(eta)
    q = _terms(eta, c)
    P = rho * R * T * q.Z
    A = R * T * q.a
    all(isfinite, (P, q.Z, A)) ||
        throw(ConvergenceError("nonfinite fixed-density result"))
    return (P_Pa=P, Z=q.Z, Ares_J_mol=A, eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`phase` is "vapor", "liquid", or "stable". Vapor/liquid select the lowest/highest
mechanically stable density root. Stable selects the minimum homogeneous
molar Gibbs energy among those roots at the supplied composition.

Ares and Sres reference an ideal gas at the same T and molar density.
Hres references the ideal gas at the same T. The additional Sres_at_P_J_mol_K
uses an ideal gas at the same T and P. kij is held constant in all derivatives.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    iso = _isotherm(T, xx, p)
    roots = _density_roots(iso, P)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root was found"))
    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        gibbs = map(roots) do e
            q = _terms(e, iso.c)
            q.Z > 0 ? q.a + q.Z - 1 - log(q.Z) : Inf
        end
        roots[argmin(gibbs)]
    end
    result = _properties(T, eta / iso.c.vfac, xx, p, masses, iso.c)
    return merge(result, (P_Pa=P, phase=String(phase),
                          density_root_count=length(roots), converged=true))
end

# Pure saturation is also used for exact binary composition endpoints.
function _pure_saturation(T, p::Parameters, index)
    pp = Parameters([p.m[index]], [p.sigma[index]], [p.epsilon[index]],
                    zeros(1, 1))
    iso = _isotherm(T, [1.0], pp)
    length(iso.segments) >= 2 || return nothing
    lower = max(0.0, _pressure_eta(last(iso.segments)[1], iso.c, T))
    upper = _pressure_eta(first(iso.segments)[2], iso.c, T)
    isfinite(upper) && upper > lower && upper > 0 || return nothing
    phigh = upper - 1e-8 * (upper - lower)
    plow = lower > 0 ? lower + 1e-8 * (upper - lower) : phigh * 1e-12

    function difference(logP)
        P = exp(logP)
        roots = _density_roots(iso, P)
        length(roots) >= 2 ||
            throw(ConvergenceError("lost a pure saturation density branch"))
        ev, el = first(roots), last(roots)
        v, l = _terms(ev, iso.c), _terms(el, iso.c)
        # The common ideal thermal reference cancels. This form avoids log(Z)
        # at very low saturation pressure on the liquid branch.
        return l.a + l.Z - v.a - v.Z + log(el / ev)
    end

    flo, fhi = difference(log(plow)), difference(log(phigh))
    if lower == 0
        for iteration in 1:8
            flo >= 0 && break
            plow *= 1e-4
            flo = difference(log(plow))
        end
    end
    flo >= 0 && fhi <= 0 || return nothing
    lp = _bisect(difference, log(plow), log(phigh); ftol=2e-10)
    abs(difference(lp)) <= 1e-8 || return nothing
    P = exp(lp)
    roots = _density_roots(iso, P)
    return (P_Pa=P, rho_liquid_mol_m3=last(roots) / iso.c.vfac,
            rho_vapor_mol_m3=first(roots) / iso.c.vfac)
end

function _fractions(u)
    if u >= 0
        t = exp(-u)
        return [1 / (1 + t), t / (1 + t)]
    else
        t = exp(u)
        return [t / (1 + t), 1 / (1 + t)]
    end
end

# Direct coexistence equations in log(rhoL), log(rhoV), log(y1/y2).
# Chemical potentials reference the same ideal T,rho state on each side.
# They remain evaluable when an intermediate Newton iterate has negative P.
function _bubble_residual(z, T, x, p, cL, pscale)
    all(isfinite, z) || return nothing
    abs(z[1]) < 700 && abs(z[2]) < 700 && abs(z[3]) < 650 || return nothing
    rhoL, rhoV = exp(z[1]), exp(z[2])
    y = _fractions(z[3])
    cV = _kernel(T, y, p)
    etaL, etaV = rhoL * cL.vfac, rhoV * cV.vfac
    0 < etaL < 0.99 && 0 < etaV < 0.99 || return nothing
    qL, qV = _terms(etaL, cL), _terms(etaV, cV)
    pL, pV = rhoL * R * T * qL.Z, rhoV * R * T * qV.Z
    all(isfinite, (qL.a, qV.a, pL, pV)) || return nothing
    muL = _chemical_potential(T, rhoL, x, p, cL, qL)
    muV = _chemical_potential(T, rhoV, y, p, cV, qV)
    f = [(pL - pV) / pscale,
         z[1] + log(x[1]) + muL[1] - z[2] - log(y[1]) - muV[1],
         z[1] + log(x[2]) + muL[2] - z[2] - log(y[2]) - muV[2]]
    all(isfinite, f) || return nothing
    return (f=f, pL=pL, pV=pV, rhoL=rhoL, rhoV=rhoV,
            etaL=etaL, etaV=etaV, cV=cV, y=y)
end

function _bubble_solution(s, cL, iteration)
    pmax = max(abs(s.pL), abs(s.pV))
    abs(s.pL - s.pV) <= max(2e-7, 2e-9 * pmax) || return nothing
    max(abs(s.f[2]), abs(s.f[3])) <= 3e-9 || return nothing
    s.pL > 0 && s.pV > 0 || return nothing
    s.rhoL > s.rhoV * (1 + 1e-5) || return nothing
    _slope(s.etaL, cL) > 0 && _slope(s.etaV, s.cV) > 0 || return nothing
    return (P_Pa=(s.pL + s.pV) / 2,
            y_vapor=s.y ./ sum(s.y),
            rho_liquid_mol_m3=s.rhoL, rho_vapor_mol_m3=s.rhoV,
            chemical_residual=max(abs(s.f[2]), abs(s.f[3])),
            pressure_residual_Pa=abs(s.pL - s.pV),
            iterations=iteration, converged=true)
end

function _attempt_bubble(T, x, p, cL, rhoL, rhoV, u, pscale)
    rhoL > rhoV * (1 + 1e-6) && rhoV > 0 || return nothing
    z = [log(rhoL), log(rhoV), u]
    residual(w) = _bubble_residual(w, T, x, p, cL, pscale)
    s = residual(z)
    s === nothing && return nothing
    for iteration in 1:90
        solution = _bubble_solution(s, cL, iteration)
        solution !== nothing && return solution
        f = s.f
        merit = sum(abs2, f)
        J = zeros(3, 3)
        step = 2e-5
        for j in 1:3
            zp, zm = copy(z), copy(z)
            zp[j] += step
            zm[j] -= step
            sp, sm = residual(zp), residual(zm)
            if sp !== nothing && sm !== nothing
                J[:, j] .= (sp.f .- sm.f) ./ (2 * step)
            elseif sp !== nothing
                J[:, j] .= (sp.f .- f) ./ step
            elseif sm !== nothing
                J[:, j] .= (f .- sm.f) ./ step
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        normal = transpose(J) * J
        gradient = transpose(J) * f
        normal_scale = max(maximum(abs, diag(normal)), 1.0)
        accepted = false
        for method in 1:7
            delta = try
                if method == 1
                    -(J \ f)
                else
                    lambda = normal_scale * 1e-8 * 100.0^(method - 2)
                    -((normal + lambda * I) \ gradient)
                end
            catch err
                if err isa SingularException || err isa PosDefException ||
                   err isa LAPACKException
                    nothing
                else
                    rethrow()
                end
            end
            delta === nothing && continue
            all(isfinite, delta) || continue
            scale = min(1.0, 0.7 / max(abs(delta[1]), abs(delta[2]), 1e-30),
                        3.0 / max(abs(delta[3]), 1e-30))
            delta .*= scale
            alpha = 1.0
            for backtrack in 1:24
                trial = z .+ alpha .* delta
                if trial[1] > trial[2] + log1p(1e-6)
                    st = residual(trial)
                    if st !== nothing &&
                       sum(abs2, st.f) < merit * (1 - 1e-4 * alpha)
                        z, s = trial, st
                        accepted = true
                        break
                    end
                end
                alpha /= 2
            end
            accepted && break
        end
        accepted || return nothing
    end
    return _bubble_solution(s, cL, 90)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary vapor-liquid bubble point. Both phases must be
mechanically stable and have distinct densities. Exact composition endpoints
use pure-fluid saturation. No critical-property database or fitted vapor
pressure correlation is used. Failure to find coexistence raises
ConvergenceError; a supercritical or single-phase input is not a bubble point.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0 || x[2] == 0
        index = x[1] == 0 ? 2 : 1
        sat = _pure_saturation(T, p, index)
        sat === nothing &&
            throw(ConvergenceError("no pure-fluid saturation state was found"))
        return merge(sat, (y_vapor=copy(x), converged=true))
    end

    isoL = _isotherm(T, x, p)
    cL = isoL.c
    isempty(isoL.segments) &&
        throw(ConvergenceError("no mechanically stable liquid branch was found"))
    pressure_scale = R * T / cL.vfac
    pmin = _pressure_eta(last(isoL.segments)[1], cL, T)
    pref = max(1.0, 0.002 * pressure_scale,
               pmin + 0.01 * abs(pmin) + 1.0)
    eroots = _density_roots(isoL, pref)
    eref = isempty(eroots) ? 0.4 : last(eroots)
    eref < 0.08 && (eref = 0.4)
    eref = min(eref, 0.7)
    rhoref = eref / cL.vfac
    qref = _terms(eref, cL)
    muref = _chemical_potential(T, rhoref, x, p, cL, qref)

    # Ideal-vapor initialization from the dense-phase chemical potentials:
    # P*y_i = rhoL*R*T*x_i*exp(mu_i^res/(R*T)).
    logweights = log.(x) .+ log(rhoref * R * T) .+ muref
    all(isfinite, logweights) ||
        throw(ConvergenceError("could not initialize coexistence calculation"))
    largest = maximum(logweights)
    logP0 = largest + log(sum(exp.(logweights .- largest)))
    P0 = exp(clamp(logP0, -600.0, log(100 * pressure_scale)))
    u0 = clamp(logweights[1] - logweights[2], -600.0, 600.0)
    y0 = _fractions(u0)
    isoV = _isotherm(T, y0, p)

    for factor in (1.0, 0.25, 4.0, 0.0625, 16.0, 0.01)
        Pseed = P0 * factor
        lroots = _density_roots(isoL, Pseed)
        vroots = _density_roots(isoV, Pseed)
        el = isempty(lroots) ? eref : last(lroots)
        el < 0.08 && (el = eref)
        rhoL = min(el, 0.8) / cL.vfac
        rhoV = isempty(vroots) ? Pseed / (R * T) :
               first(vroots) / isoV.c.vfac
        rhoV = min(rhoV, 0.4 * rhoL, 0.15 / isoV.c.vfac)
        pscale = max(Pseed, R * T * rhoL * 1e-4, 1.0)
        solution = _attempt_bubble(T, x, p, cL, rhoL, rhoV, u0, pscale)
        solution !== nothing && return solution
    end

    # Additional composition and density starts handle poor ideal-vapor seeds.
    ux = log(x[1]) - log(x[2])
    for u in (u0, clamp(u0 + 4, -600.0, 600.0),
              clamp(u0 - 4, -600.0, 600.0), ux, 0.0, 8.0, -8.0)
        y = _fractions(u)
        cV = _kernel(T, y, p)
        for el in (0.3, 0.5)
            rhoL = el / cL.vfac
            rhoV = min(P0 / (R * T), 0.2 * rhoL, 0.06 / cV.vfac)
            pscale = max(P0, R * T * rhoL * 1e-4, 1.0)
            solution = _attempt_bubble(T, x, p, cL, rhoL, rhoV, u, pscale)
            solution !== nothing && return solution
        end
    end
    throw(ConvergenceError(
        "binary bubble point did not converge to distinct, mechanically stable " *
        "phases; coexistence may be absent at this temperature and composition"))
end

end