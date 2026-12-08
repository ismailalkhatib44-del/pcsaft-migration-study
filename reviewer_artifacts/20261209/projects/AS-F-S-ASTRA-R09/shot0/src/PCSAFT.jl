module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const NUMBER_DENSITY_FACTOR = N_A / ANGSTROM3_PER_M3
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-10

# Gross and Sadowski (2001), Table 1, coefficient index 0:6.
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

# A local second-order forward differentiation scalar. The derivatives are
# actual derivatives, not Taylor coefficients. No numerical differentiation
# is used for the EOS, chemical potentials, or caloric properties.
struct Jet <: Number
    v::Float64
    d1::Float64
    d2::Float64
end

Jet(x::Real) = Jet(Float64(x), 0.0, 0.0)
_value(x::Real) = Float64(x)
_value(x::Jet) = x.v

Base.zero(::Type{Jet}) = Jet(0.0)
Base.zero(::Jet) = Jet(0.0)
Base.one(::Type{Jet}) = Jet(1.0)
Base.one(::Jet) = Jet(1.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d1 + b.d1, a.d2 + b.d2)
Base.:+(a::Jet, b::Real) = a + Jet(b)
Base.:+(a::Real, b::Jet) = Jet(a) + b
Base.:+(a::Jet) = a

Base.:-(a::Jet) = Jet(-a.v, -a.d1, -a.d2)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a - Jet(b)
Base.:-(a::Real, b::Jet) = Jet(a) - b

Base.:*(a::Jet, b::Jet) = Jet(
    a.v * b.v,
    a.d1 * b.v + a.v * b.d1,
    a.d2 * b.v + 2.0 * a.d1 * b.d1 + a.v * b.d2)
Base.:*(a::Jet, b::Real) = a * Jet(b)
Base.:*(a::Real, b::Jet) = Jet(a) * b

function Base.inv(a::Jet)
    v = inv(a.v)
    return Jet(v, -a.d1 * v^2,
               2.0 * a.d1^2 * v^3 - a.d2 * v^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::Jet) = Float64(a) * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    v = a.v^n
    d = n * a.v^(n - 1)
    dd = n * (n - 1) * a.v^(n - 2)
    return Jet(v, d * a.d1, dd * a.d1^2 + d * a.d2)
end

function Base.exp(a::Jet)
    v = exp(a.v)
    return Jet(v, v * a.d1, v * (a.d2 + a.d1^2))
end

function Base.log(a::Jet)
    return Jet(log(a.v), a.d1 / a.v,
               a.d2 / a.v - (a.d1 / a.v)^2)
end

function Base.log1p(a::Jet)
    q = 1.0 + a.v
    return Jet(log1p(a.v), a.d1 / q,
               a.d2 / q - (a.d1 / q)^2)
end

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    sigmaij::Matrix{Float64}
    epsilonij::Matrix{Float64}
end

function _positive(value, name)
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, n, name; positive=false)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    length(value) == n ||
        throw(DimensionMismatch("$name must have $n entries"))
    v = Float64.(collect(value))
    all(isfinite, v) ||
        throw(ArgumentError("$name contains a nonfinite entry"))
    if positive
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$name entries must be positive"))
    end
    return v
end

function _inputs(x, m, sigma, epsilon, kij)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    xx = _vector(x, n, "x")
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, n, "m"; positive=true)
    ss = _vector(sigma, n, "sigma_A"; positive=true)
    ee = _vector(epsilon, n, "epsilon_K"; positive=true)
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) ||
        throw(ArgumentError("kij contains a nonfinite entry"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    sij = [(ss[i] + ss[j]) / 2.0 for i in 1:n, j in 1:n]
    eij = [sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - kk[i, j])
           for i in 1:n, j in 1:n]
    return xx, Parameters(mm, ss, ee, sij, eij)
end

function _pure(p::Parameters, i)
    return Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]],
                      reshape([p.sigma[i]], 1, 1),
                      reshape([p.epsilon[i]], 1, 1))
end

# Temperature/composition quantities. Composition derivatives deliberately
# hold all other x_j fixed; normalization is performed only at the public API.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    q0 = 0.0
    q1 = 0.0
    q2 = 0.0
    q3 = 0.0
    for i in 1:n
        xm = x[i] * p.m[i]
        q0 = q0 + xm
        q1 = q1 + xm * d[i]
        q2 = q2 + xm * d[i]^2
        q3 = q3 + xm * d[i]^3
    end

    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        v = x[i] * x[j] * p.m[i] * p.m[j] * p.sigmaij[i, j]^3
        e = p.epsilonij[i, j] / T
        s1 = s1 + v * e
        s2 = s2 + v * e^2
    end

    f1 = (q0 - 1.0) / q0
    f2 = f1 * (q0 - 2.0) / q0
    aa = [A0[j] + f1 * A1[j] + f2 * A2[j] for j in 1:7]
    bb = [B0[j] + f1 * B1[j] + f2 * B2[j] for j in 1:7]
    cn = (pi / 6.0) * q3
    return (
        mbar=q0, d=d,
        weights=[x[i] * (p.m[i] - 1.0) for i in 1:n],
        h1=q1 * q2 / (q0 * q3),
        h2=q2^3 / (q0 * q3^2),
        z2ratio=q2 / q3,
        cn=cn, vol=cn * NUMBER_DENSITY_FACTOR,
        s1=s1, s2=s2, aa=aa, bb=bb)
end

# Ares/(nRT), Appendix A. The hard-sphere expression has been rewritten
# using density-independent moment ratios, removing all 0/0 limits at rho=0.
function _energy(eta, c)
    q = 1.0 - eta
    z2 = eta * c.z2ratio
    ahs = 3.0 * c.h1 * eta / q +
          c.h2 * eta / q^2 +
          (c.h2 - 1.0) * log1p(-eta)
    ahc = c.mbar * ahs
    for i in eachindex(c.d)
        t = c.d[i] / 2.0
        gm1 = eta / q + 3.0 * t * z2 / q^2 +
              2.0 * t^2 * z2^2 / q^3
        ahc = ahc - c.weights[i] * log1p(gm1)
    end

    i1 = c.aa[7]
    i2 = c.bb[7]
    for j in 6:-1:1
        i1 = i1 * eta + c.aa[j]
        i2 = i2 * eta + c.bb[j]
    end
    den = 1.0 +
          c.mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
          (1.0 - c.mbar) *
          (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
          (q * (2.0 - eta))^2
    c1 = inv(den)
    adisp = -pi * (eta / c.cn) *
            (2.0 * i1 * c.s1 + c.mbar * c1 * i2 * c.s2)
    return ahc + adisp
end

# eta * exp(t) seeds give derivatives with respect to log density.
# B = (dP/drho)/(RT) is the mechanical stability indicator.
function _at_eta(T::Float64, eta::Float64, c)
    a = _energy(Jet(eta, eta, eta), c)
    z = 1.0 + a.d1
    rho = eta / c.vol
    return (a=a.v, Z=z, rho=rho, P=R * T * rho * z,
            B=z + a.d2, eta=eta)
end

function _chemical(T::Float64, rho::Float64, x, p::Parameters, c)
    s = _at_eta(T, rho * c.vol, c)
    n = length(x)
    ax = zeros(n)
    for k in 1:n
        xj = [Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        cj = _context(T, xj, p)
        aj = _energy(rho * cj.vol, cj)
        ax[k] = aj.d1
    end
    correction = sum(x .* ax)
    mu = [s.a + s.Z - 1.0 + ax[k] - correction for k in 1:n]
    return merge(s, (mu=mu,))
end

function _check_eta(eta)
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be in [0, pi/(3sqrt(2)))"))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT EOS at a specified molar
density. Zero density is supported. Negative pressure and mechanically
unstable states are legitimate EOS evaluations; inspect `mechanically_stable`.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _context(T, xx, p)
    eta = rho * c.vol
    _check_eta(eta)
    s = _at_eta(T, eta, c)
    ok = all(isfinite, (s.P, s.Z, s.a, s.B))
    return (P_Pa=s.P, Z=s.Z, Ares_J_mol=R * T * s.a,
            converged=ok, eta=eta,
            dP_drho_J_mol=R * T * s.B,
            mechanically_stable=s.B > 0.0)
end

function _bisect_stability(T, c, lo, hi, flo)
    for iteration in 1:65
        mid = (lo + hi) / 2.0
        fm = _at_eta(T, mid, c).B
        if fm == 0.0 || hi - lo < 2.0e-14
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2.0
end

# Find mechanically stable monotone pressure intervals. A logarithmic mesh
# resolves the vapor limit; a dense linear mesh resolves liquid spinodals.
function _curve(T::Float64, x, p::Parameters)
    c = _context(T, x, p)
    grid = vcat([0.0],
                exp.(collect(range(log(1.0e-14), log(0.025); length=100))),
                collect(range(0.00025, ETA_MAX; length=1200)))
    sort!(grid)
    unique!(grid)
    bounds = Float64[0.0]
    previous = grid[1]
    bp = _at_eta(T, previous, c).B
    for eta in grid[2:end]
        b = _at_eta(T, eta, c).B
        if isfinite(b) && isfinite(bp)
            if signbit(b) != signbit(bp)
                root = _bisect_stability(T, c, previous, eta, bp)
                if root > bounds[end] + 1.0e-12
                    push!(bounds, root)
                end
            end
        end
        previous = eta
        bp = b
    end
    push!(bounds, ETA_MAX)
    branches = NamedTuple[]
    for j in 1:(length(bounds) - 1)
        lo, hi = bounds[j], bounds[j + 1]
        mid = (lo + hi) / 2.0
        sm = _at_eta(T, mid, c)
        if isfinite(sm.B) && sm.B > 0.0
            pl = _at_eta(T, lo, c).P
            ph = _at_eta(T, hi, c).P
            if isfinite(pl) && isfinite(ph) && ph > pl
                push!(branches, (lo=lo, hi=hi, plo=pl, phi=ph))
            end
        end
    end
    return (c=c, branches=branches)
end

function _root_eta(T, P, c, branch)
    lo, hi = branch.lo, branch.hi
    eta = clamp(P * c.vol / (R * T), lo, hi)
    if !(lo < eta < hi)
        eta = (lo + hi) / 2.0
    end
    best = eta
    best_error = Inf
    for iteration in 1:110
        s = _at_eta(T, eta, c)
        f = s.P - P
        if abs(f) < best_error
            best, best_error = eta, abs(f)
        end
        tolerance = max(1.0e-11 * abs(P),
                        5.0e-14 * R * T * max(s.rho, 1.0e-300))
        abs(f) <= tolerance && return eta
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        derivative = (R * T / c.vol) * s.B
        trial = eta - f / derivative
        if !isfinite(trial) || !(lo < trial < hi)
            trial = (lo + hi) / 2.0
        end
        if trial == eta || trial == lo || trial == hi
            return best
        end
        eta = trial
    end
    return best
end

function _roots(T, P, curve)
    roots = NamedTuple[]
    tol = max(1.0e-10 * P, 1.0e-8)
    for branch in curve.branches
        if branch.plo - tol <= P <= branch.phi + tol
            eta = _root_eta(T, P, curve.c, branch)
            s = _at_eta(T, eta, curve.c)
            pressure_ok = abs(s.P - P) <= max(2.0e-7 * P, 2.0e-6)
            if s.B > 0.0 && s.Z > 0.0 && pressure_ok &&
               all(isfinite, (s.a, s.Z, s.rho, s.P))
                if isempty(roots) ||
                   abs(s.rho - roots[end].rho) > 1.0e-8 * s.rho
                    push!(roots, s)
                end
            end
        end
    end
    sort!(roots; by=s -> s.rho)
    return roots
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Ures_J_mol=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "vapor", "liquid", or "stable".
The first two select the lowest/highest mechanically stable density root.
"stable" selects the smallest molar Gibbs energy among roots at the supplied
composition; this is not a mixture flash.

`Sres_J_mol_K` uses the same-temperature, same-density ideal-gas reference,
matching the supplied public reference table. `Sres_TP_J_mol_K` additionally
provides the same-temperature, same-pressure convention of Appendix A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    mass = _vector(molar_mass_g_mol, length(xx), "molar_mass_g_mol";
                   positive=true)
    ph = lowercase(string(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    curve = _curve(T, xx, p)
    roots = _roots(T, P, curve)
    isempty(roots) &&
        return _failed_state(length(xx), "No resolved mechanically stable density root")

    if ph == "vapor"
        selected = roots[1]
    elseif ph == "liquid"
        selected = roots[end]
    else
        gibbs = [s.a + s.Z - 1.0 - log(s.Z) for s in roots]
        selected = roots[argmin(gibbs)]
    end
    rho = selected.rho
    s = _chemical(T, rho, xx, p, curve.c)
    ct = _context(Jet(T, T, 0.0), xx, p)
    at = _energy(rho * ct.vol, ct)
    art = R * T
    ar = art * s.a
    ur = -art * at.d1
    hr = ur + art * (s.Z - 1.0)
    sr = R * (-at.d1 - s.a)
    sr_tp = sr + R * log(s.Z)
    gr = art * (s.a + s.Z - 1.0 - log(s.Z))
    lnphi = s.mu .- log(s.Z)
    ok = all(isfinite, (rho, s.Z, ar, ur, hr, sr, sr_tp, gr)) &&
         all(isfinite, lnphi)
    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(xx .* mass) / 1000.0,
        Z=s.Z, Ares_J_mol=ar, Hres_J_mol=hr,
        Sres_J_mol_K=sr, Sres_TP_J_mol_K=sr_tp,
        Ures_J_mol=ur, Gres_J_mol=gr, lnphi=lnphi,
        converged=ok, P_calculated_Pa=s.P, eta=s.eta,
        mechanically_stable=s.B > 0.0, density_root_count=length(roots),
        message=ok ? "converged" : "Nonfinite thermodynamic result")
end

# Pure saturation, also used to construct parameter-based binary initial
# guesses. All saturation values are solved from the EOS, never tabulated.
function _saturation(T::Float64, p::Parameters)
    curve = _curve(T, [1.0], p)
    length(curve.branches) >= 2 || return nothing
    vapor = curve.branches[1]
    liquid = curve.branches[end]
    pmax = min(vapor.phi, liquid.phi)
    pmin = max(0.0, vapor.plo, liquid.plo)
    isfinite(pmax) && pmax > pmin && pmax > 0.0 || return nothing
    high = pmax * (1.0 - 1.0e-9)
    low = pmin > 0.0 ? pmin * (1.0 + 1.0e-9) : high * 1.0e-12
    high > low > 0.0 || return nothing

    function mismatch(P)
        el = _root_eta(T, P, curve.c, liquid)
        ev = _root_eta(T, P, curve.c, vapor)
        sl = _at_eta(T, el, curve.c)
        sv = _at_eta(T, ev, curve.c)
        sl.rho > sv.rho > 0.0 || return nothing
        # Equivalent to ln(phi_l/phi_v), avoiding log of an almost-zero
        # liquid Z when low saturation pressure approaches roundoff.
        zl = P / (R * T * sl.rho)
        zv = P / (R * T * sv.rho)
        f = sl.a - sv.a + zl - zv + log(sl.rho / sv.rho)
        return (f=f, sl=sl, sv=sv)
    end

    fl = mismatch(low)
    fh = mismatch(high)
    (fl === nothing || fh === nothing) && return nothing
    if pmin == 0.0
        for j in 1:18
            fl.f >= 0.0 && break
            low *= 1.0e-8
            low > 1.0e-280 || return nothing
            fl = mismatch(low)
            fl === nothing && return nothing
        end
    end
    isfinite(fl.f) && isfinite(fh.f) &&
        fl.f >= 0.0 && fh.f <= 0.0 || return nothing
    llo, lhi = log(low), log(high)
    result = fl
    P = low
    for iteration in 1:100
        lp = (llo + lhi) / 2.0
        P = exp(lp)
        result = mismatch(P)
        result === nothing && return nothing
        abs(result.f) < 2.0e-11 && break
        if result.f > 0.0
            llo = lp
        else
            lhi = lp
        end
    end
    sl, sv = result.sl, result.sv
    pressure_tolerance = max(2.0e-7 * P, 3.0e-6)
    if abs(result.f) <= 2.0e-8 &&
       abs(sl.P - P) <= pressure_tolerance &&
       abs(sv.P - P) <= pressure_tolerance &&
       sl.B > 0.0 && sv.B > 0.0 &&
       sl.rho > 1.001 * sv.rho
        return (P=P, rhol=sl.rho, rhov=sv.rho)
    end
    return nothing
end

# Stable logistic evaluation retains a very small second component even
# when the first component rounds to one in Float64.
function _logistic_pair(w)
    if w >= 0.0
        t = exp(-w)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(w)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _bubble_residual(v, T, x, p, cl, pressure_scale)
    all(isfinite, v) || return nothing
    all(t -> abs(t) < 650.0, v) || return nothing
    rhol, rhov = exp(v[1]), exp(v[2])
    rhol > (1.0 + 2.0e-4) * rhov || return nothing
    y = _logistic_pair(v[3])
    all(t -> t > 0.0, y) || return nothing
    cv = _context(T, y, p)
    el, ev = rhol * cl.vol, rhov * cv.vol
    0.0 < el < ETA_MAX && 0.0 < ev < ETA_MAX || return nothing

    sl = _chemical(T, rhol, x, p, cl)
    sv = _chemical(T, rhov, y, p, cv)
    f = [
        (sl.P - sv.P) / pressure_scale,
        log(x[1]) - log(y[1]) + v[1] - v[2] + sl.mu[1] - sv.mu[1],
        log(x[2]) - log(y[2]) + v[1] - v[2] + sl.mu[2] - sv.mu[2]]
    all(isfinite, f) || return nothing
    return (f=f, sl=sl, sv=sv, y=y)
end

_norminf(v) = maximum(abs.(v))

function _bubble_newton(T, x, p, cl, eta_l, ratio, y1)
    y1 = clamp(y1, 1.0e-14, 1.0 - 1.0e-14)
    rhol = eta_l / cl.vol
    rhov = rhol * ratio
    v = [log(rhol), log(rhov), log(y1) - log1p(-y1)]
    pressure_scale = max(R * T * rhov, 1.0e-200)
    result = _bubble_residual(v, T, x, p, cl, pressure_scale)
    result === nothing && return nothing

    for iteration in 1:90
        norm0 = _norminf(result.f)
        if norm0 < 5.0e-10
            return merge(result, (iterations=iteration,))
        end
        jac = zeros(3, 3)
        for j in 1:3
            h = 1.0e-5
            vp, vm = copy(v), copy(v)
            vp[j] += h
            vm[j] -= h
            fp = _bubble_residual(vp, T, x, p, cl, pressure_scale)
            fm = _bubble_residual(vm, T, x, p, cl, pressure_scale)
            if fp !== nothing && fm !== nothing
                jac[:, j] = (fp.f - fm.f) / (2.0 * h)
            elseif fp !== nothing
                jac[:, j] = (fp.f - result.f) / h
            elseif fm !== nothing
                jac[:, j] = (result.f - fm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, jac) || return nothing
        accepted = false

        # First try Newton, then progressively regularized least-squares
        # directions if the Jacobian is ill-conditioned or the step fails.
        for damping in (0.0, 1.0e-6, 1.0e-3, 0.1, 10.0)
            step = try
                if damping == 0.0
                    -(jac \ result.f)
                else
                    -((transpose(jac) * jac + damping * I) \
                      (transpose(jac) * result.f))
                end
            catch err
                if err isa SingularException || err isa PosDefException
                    continue
                else
                    rethrow()
                end
            end
            all(isfinite, step) || continue
            step_norm = _norminf(step)
            if step_norm > 3.0
                step *= 3.0 / step_norm
            end
            alpha = 1.0
            for line_iteration in 1:22
                candidate_v = v + alpha * step
                candidate = _bubble_residual(candidate_v, T, x, p, cl,
                                             pressure_scale)
                if candidate !== nothing &&
                   _norminf(candidate.f) < norm0 * (1.0 - 1.0e-4 * alpha)
                    v = candidate_v
                    result = candidate
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _failed_bubble(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _verify_bubble(candidate, T, x, p, liquid_curve)
    candidate === nothing && return nothing
    sl, sv = candidate.sl, candidate.sv
    P = (sl.P + sv.P) / 2.0
    isfinite(P) && P > 0.0 || return nothing
    sl.B > 1.0e-8 && sv.B > 1.0e-8 || return nothing
    sl.rho > 1.001 * sv.rho || return nothing
    abs(sl.P - sv.P) <= max(2.0e-7 * P, 2.0e-6) || return nothing
    maximum(abs.(candidate.f[2:3])) <= 2.0e-8 || return nothing
    lr = _roots(T, P, liquid_curve)
    vr = _roots(T, P, _curve(T, candidate.y, p))
    isempty(lr) && return nothing
    isempty(vr) && return nothing
    abs(lr[end].rho / sl.rho - 1.0) <= 2.0e-5 || return nothing
    abs(vr[1].rho / sv.rho - 1.0) <= 2.0e-5 || return nothing

    # Recheck the requested fugacity equality with each phase's actual Z.
    logf_l = log.(x) + sl.mu .- log(sl.Z)
    logf_v = log.(candidate.y) + sv.mu .- log(sv.Z)
    err = maximum(abs.(logf_l - logf_v))
    isfinite(err) && err < 5.0e-7 || return nothing
    y = candidate.y / sum(candidate.y)
    return (
        P_Pa=P, y_vapor=y,
        rho_liquid_mol_m3=sl.rho, rho_vapor_mol_m3=sv.rho,
        converged=true, fugacity_log_error=err,
        pressure_relative_error=abs(sl.P - sv.P) / P,
        iterations=candidate.iterations, message="converged")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid coexistence using pressure and both
component chemical-potential equalities. Endpoint compositions reduce to
pure saturation. A one-component input is also accepted.

Success requires positive pressure, two distinct mechanically stable
densities, the liquid/vapor density branches, and checked fugacity equality.
Unresolved or absent coexistence returns `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    n = length(x)
    _vector(molar_mass_g_mol, n, "molar_mass_g_mol"; positive=true)

    if n == 1 || any(t -> t == 0.0, x)
        index = argmax(x)
        sat = _saturation(T, _pure(p, index))
        sat === nothing &&
            return _failed_bubble(n, "No resolved pure-fluid coexistence")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhol,
                rho_vapor_mol_m3=sat.rhov, converged=true,
                message="converged: pure-component endpoint")
    end

    liquid_curve = _curve(T, x, p)
    cl = liquid_curve.c
    isempty(liquid_curve.branches) &&
        return _failed_bubble(n, "No resolved liquid density branch")

    volatility = zeros(2)
    for i in 1:2
        sat = _saturation(T, _pure(p, i))
        if sat !== nothing
            volatility[i] = sat.P
        else
            # A dimensionally consistent, parameter-only initialization
            # heuristic for supercritical components. It is never used in
            # thermodynamic properties or convergence criteria.
            tc_guess = p.epsilon[i] * (0.8 + 0.5 * p.m[i])
            pc_guess = 0.12 * R * tc_guess /
                       (NUMBER_DENSITY_FACTOR * p.m[i] * p.sigma[i]^3)
            volatility[i] = pc_guess *
                            exp(clamp(5.0 * (1.0 - tc_guess / T), -100.0, 50.0))
        end
    end
    pguess = sum(x .* volatility)
    isfinite(pguess) && pguess > 0.0 ||
        return _failed_bubble(n, "Could not construct finite initial estimates")
    yguess = x .* volatility
    yguess ./= sum(yguess)

    lr = _roots(T, pguess, liquid_curve)
    eta_guess = isempty(lr) ? 0.42 : clamp(lr[end].eta, 0.12, 0.65)
    rhoguess_l = eta_guess / cl.vol
    vapor_curve = _curve(T, yguess, p)
    vr = _roots(T, pguess, vapor_curve)
    rhoguess_v = isempty(vr) ? pguess / (R * T) : vr[1].rho
    ratio_guess = clamp(rhoguess_v / rhoguess_l, 1.0e-12, 0.65)

    first_candidate = _bubble_newton(T, x, p, cl, eta_guess,
                                     ratio_guess, yguess[1])
    answer = _verify_bubble(first_candidate, T, x, p, liquid_curve)
    answer !== nothing && return answer

    # Multiple density/composition basins, with no compound identities.
    ys = unique([yguess[1], x[1], 0.05, 0.25, 0.5, 0.75, 0.95, 0.005, 0.995])
    etas = unique([eta_guess, 0.45, 0.30, 0.55])
    ratios = unique([ratio_guess, 0.001, 0.03, 0.15, 0.5])
    for y1 in ys, eta_l in etas, ratio in ratios
        candidate = _bubble_newton(T, x, p, cl, eta_l, ratio, y1)
        candidate === nothing && continue
        answer = _verify_bubble(candidate, T, x, p, liquid_curve)
        answer !== nothing && return answer
    end
    return _failed_bubble(n,
        "No distinct vapor-liquid solution resolved; state may be single-phase or near critical")
end

end