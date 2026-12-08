module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_LIMIT = pi / (3 * sqrt(2.0))
const ETA_MAX = ETA_LIMIT * (1 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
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

# A scalar forward derivative. This differentiates the implemented Helmholtz
# energy, including every explicit composition and temperature dependence.
struct _Dual <: Real
    v::Float64
    d::Float64
end

Base.zero(::Type{_Dual}) = _Dual(0.0, 0.0)
Base.zero(::_Dual) = zero(_Dual)
Base.one(::Type{_Dual}) = _Dual(1.0, 0.0)
Base.one(::_Dual) = one(_Dual)
Base.:+(a::_Dual, b::_Dual) = _Dual(a.v + b.v, a.d + b.d)
Base.:+(a::_Dual, b::Real) = _Dual(a.v + b, a.d)
Base.:+(a::Real, b::_Dual) = b + a
Base.:-(a::_Dual) = _Dual(-a.v, -a.d)
Base.:-(a::_Dual, b::_Dual) = _Dual(a.v - b.v, a.d - b.d)
Base.:-(a::_Dual, b::Real) = _Dual(a.v - b, a.d)
Base.:-(a::Real, b::_Dual) = _Dual(a - b.v, -b.d)
Base.:*(a::_Dual, b::_Dual) = _Dual(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::_Dual, b::Real) = _Dual(a.v * b, a.d * b)
Base.:*(a::Real, b::_Dual) = b * a
Base.:/(a::_Dual, b::_Dual) =
    _Dual(a.v / b.v, (a.d - (a.v / b.v) * b.d) / b.v)
Base.:/(a::_Dual, b::Real) = _Dual(a.v / b, a.d / b)
Base.:/(a::Real, b::_Dual) =
    _Dual(a / b.v, -(a / b.v) * b.d / b.v)
Base.inv(a::_Dual) = 1 / a
function Base.:^(a::_Dual, n::Integer)
    n == 0 && return one(a)
    return _Dual(a.v^n, n * a.v^(n - 1) * a.d)
end
Base.exp(a::_Dual) = _Dual(exp(a.v), exp(a.v) * a.d)
Base.log(a::_Dual) = _Dual(log(a.v), a.d / a.v)
Base.log1p(a::_Dual) = _Dual(log1p(a.v), a.d / (1 + a.v))

struct _Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    pair1::Matrix{Float64}
    pair2::Matrix{Float64}
end

function _vector(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$label must contain finite numbers"))
    return a
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    z = Float64(v)
    isfinite(z) && z > 0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return z
end

function _parameters(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    1 <= n <= 2 || throw(ArgumentError("one or two components are supported"))
    length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("component parameter lengths differ"))
    all(v -> v > 0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    p1 = zeros(n, n)
    p2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = ss[i] / 2 + ss[j] / 2
        eij = sqrt(ee[i]) * sqrt(ee[j]) * (1 - kk[i, j])
        prefactor = mm[i] * mm[j] * sij^3
        p1[i, j] = prefactor * eij
        p2[i, j] = prefactor * eij^2
    end
    all(isfinite, p1) && all(isfinite, p2) ||
        throw(ArgumentError("parameter magnitudes overflow Float64"))
    return _Parameters(mm, ss, ee, kk, p1, p2)
end

function _composition(x, n)
    xx = _vector(x, "composition")
    length(xx) == n || throw(DimensionMismatch("composition length differs from n"))
    all(v -> v >= 0, xx) || throw(ArgumentError("composition cannot be negative"))
    s = sum(xx)
    s > 0 && isfinite(s) || throw(ArgumentError("composition has zero or invalid sum"))
    abs(s - 1) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one"))
    return xx ./ s
end

function _masses(mass, n)
    mm = _vector(mass, "molar_mass_g_mol")
    length(mm) == n || throw(DimensionMismatch("molar mass length differs from n"))
    all(v -> v > 0, mm) || throw(ArgumentError("molar masses must be positive"))
    return mm
end

# Temperature/composition-dependent quantities. This function deliberately
# does not normalize x: unconstrained mole-fraction derivatives are required
# in the chemical-potential projection.
function _prepare(T, x, p::_Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)) for i in 1:n]
    z = zero(T + x[1])
    M0 = z
    M1 = z
    M2 = z
    M3 = z
    for i in 1:n
        w = x[i] * p.m[i]
        M0 += w
        M1 += w * d[i]
        M2 += w * d[i]^2
        M3 += w * d[i]^3
    end
    f1 = (M0 - 1) / M0
    f2 = f1 * (M0 - 2) / M0
    aa = [A0[i] + f1 * A1[i] + f2 * A2[i] for i in 1:7]
    bb = [B0[i] + f1 * B1[i] + f2 * B2[i] for i in 1:7]
    s1 = z
    s2 = z
    for i in 1:n, j in 1:n
        w = x[i] * x[j]
        s1 += w * p.pair1[i, j]
        s2 += w * p.pair2[i, j]
    end
    s1 /= T
    s2 /= T^2
    return (
        cap=(N_A * ANGSTROM3 * pi / 6) * M3,
        number_per_eta=6 / (pi * M3),
        mbar=M0,
        ratio1=M1 * M2 / (M0 * M3),
        ratio2=M2^3 / (M0 * M3^2),
        q=[(d[i] / 2) * M2 / M3 for i in 1:n],
        chain=[x[i] * (p.m[i] - 1) for i in 1:n],
        aa=aa, bb=bb, s1=s1, s2=s2
    )
end

# Returns a = Ares/(n R T), and total Z. The moment-ratio form of A.6
# removes divisions by density and is regular at eta = 0.
function _at_eta(eta, c)
    u = 1 - eta
    ahs = 3 * c.ratio1 * eta / u +
          c.ratio2 * eta / u^2 +
          (c.ratio2 - 1) * log1p(-eta)
    zhs = eta / u +
          3 * c.ratio1 * eta / u^2 +
          c.ratio2 * eta^2 * (3 - eta) / u^3
    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.q)
        q = c.q[i]
        gm1 = eta / u + 3 * q * eta / u^2 + 2 * q^2 * eta^2 / u^3
        rdg = eta / u^2 +
              q * (3 * eta / u^2 + 6 * eta^2 / u^3) +
              q^2 * (4 * eta^2 / u^3 + 6 * eta^3 / u^4)
        ahc -= c.chain[i] * log1p(gm1)
        zhc -= c.chain[i] * rdg / (1 + gm1)
    end

    I1 = c.aa[7]
    I2 = c.bb[7]
    D1 = 7 * c.aa[7]
    D2 = 7 * c.bb[7]
    for k in 6:-1:1
        I1 = eta * I1 + c.aa[k]
        I2 = eta * I2 + c.bb[k]
        D1 = eta * D1 + k * c.aa[k]
        D2 = eta * D2 + k * c.bb[k]
    end

    f = (8 * eta - 2 * eta^2) / u^4
    g = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (u * (2 - eta))^2
    C1 = 1 / (1 + c.mbar * f + (1 - c.mbar) * g)
    C2 = -C1^2 * (
        c.mbar * (-4 * eta^2 + 20 * eta + 8) / u^5 +
        (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u * (2 - eta))^3
    )
    number_density = eta * c.number_per_eta
    adisp = -2 * pi * number_density * I1 * c.s1 -
            pi * number_density * c.mbar * C1 * I2 * c.s2
    zdisp = -2 * pi * number_density * D1 * c.s1 -
            pi * number_density * c.mbar *
            (C1 * D2 + C2 * eta * I2) * c.s2
    return (a=ahc + adisp, Z=1 + zhc + zdisp)
end

_qpressure(eta, c) = eta * _at_eta(eta, c).Z

function _slope(eta, c)
    z = _at_eta(_Dual(eta, 1.0), c).Z
    return z.v + eta * z.d
end

_opposite(a, b) = (a < 0 && b > 0) || (a > 0 && b < 0)

function _bisect(f, a, b; maxiter=180)
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) || error("nonfinite root bracket")
    fa == 0 && return a
    fb == 0 && return b
    _opposite(fa, fb) || error("root is not bracketed")
    for unused in 1:maxiter
        mid = a + (b - a) / 2
        (mid == a || mid == b) && return mid
        fm = f(mid)
        isfinite(fm) || error("nonfinite residual during root solution")
        fm == 0 && return mid
        if _opposite(fa, fm)
            b = mid
            fb = fm
        else
            a = mid
            fa = fm
        end
        b - a <= 8 * eps(Float64) * max(abs(a), abs(b), floatmin(Float64)) &&
            return a + (b - a) / 2
    end
    return a + (b - a) / 2
end

function _minimum(f, a, b)
    w = (sqrt(5.0) - 1) / 2
    c = b - w * (b - a)
    d = a + w * (b - a)
    fc = f(c)
    fd = f(d)
    for unused in 1:55
        if fc < fd
            b = d
            d = c
            fd = fc
            c = b - w * (b - a)
            fc = f(c)
        else
            a = c
            c = d
            fc = fd
            d = a + w * (b - a)
            fd = f(d)
        end
    end
    return (a + b) / 2
end

function _deduplicate(v)
    sort!(v)
    out = Float64[]
    for z in v
        if isempty(out) ||
           abs(z - out[end]) > 1.0e-11 * max(abs(z), abs(out[end]), 1.0e-12)
            push!(out, z)
        end
    end
    return out
end

# Locate spinodals first, then solve pressure only on increasing branches.
# Refined slope extrema help resolve narrow near-critical loops.
function _geometry(c)
    grid = vcat(
        collect(range(0.0, ETA_MAX; length=801)),
        exp.(range(log(1.0e-12), log(0.03); length=100))
    )
    grid = _deduplicate(grid)
    slopes = [_slope(t, c) for t in grid]
    all(isfinite, slopes) || error("nonfinite EOS slope in density search")
    extra = Float64[]
    for i in 2:(length(grid) - 1)
        if slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            push!(extra, _minimum(t -> _slope(t, c), grid[i - 1], grid[i + 1]))
        elseif slopes[i] > slopes[i - 1] && slopes[i] > slopes[i + 1]
            push!(extra, _minimum(t -> -_slope(t, c), grid[i - 1], grid[i + 1]))
        end
    end
    if !isempty(extra)
        grid = _deduplicate(vcat(grid, extra))
        slopes = [_slope(t, c) for t in grid]
    end
    spin = Float64[]
    for i in 1:(length(grid) - 1)
        slopes[i] == 0 && push!(spin, grid[i])
        if _opposite(slopes[i], slopes[i + 1])
            push!(spin, _bisect(t -> _slope(t, c), grid[i], grid[i + 1]))
        end
    end
    bounds = _deduplicate(vcat([0.0], spin, [ETA_MAX]))
    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(bounds) - 1)
        a, b = bounds[i], bounds[i + 1]
        _slope((a + b) / 2, c) > 0 && push!(intervals, (a, b))
    end
    return (intervals=intervals, spinodals=spin)
end

function _root_interval(c, target, interval)
    a, b = interval
    qa = _qpressure(a, c)
    qb = _qpressure(b, c)
    qa <= target <= qb || return nothing
    qa == target && return a
    qb == target && return b
    if a == 0 && target > 0
        # A dilute-gas bracket retains relative accuracy at very small P.
        hi = min(b, max(2 * target, floatmin(Float64)))
        while hi < b && _qpressure(hi, c) < target
            hi = min(b, 2 * hi)
        end
        b = hi
    end
    return _bisect(t -> _qpressure(t, c) - target, a, b)
end

function _density_roots(T, P, c; geometry=nothing)
    geo = geometry === nothing ? _geometry(c) : geometry
    target = P * c.cap / (R * T)
    target > 0 && isfinite(target) ||
        error("pressure or density scale is outside Float64 range")
    roots = Float64[]
    for interval in geo.intervals
        r = _root_interval(c, target, interval)
        r === nothing || push!(roots, r)
    end
    return _deduplicate(roots)
end

# mu is the dimensionless residual chemical potential at fixed T,V.
function _chemical(T, rho, x, p, c=_prepare(T, x, p))
    eta = rho * c.cap
    w = _at_eta(eta, c)
    grad = zeros(length(x))
    for i in eachindex(x)
        xd = [_Dual(x[j], i == j ? 1.0 : 0.0) for j in eachindex(x)]
        cd = _prepare(T, xd, p)
        grad[i] = _at_eta(rho * cd.cap, cd).a.d
    end
    centered = sum(x .* grad)
    mu = [w.a + w.Z - 1 + grad[i] - centered for i in eachindex(x)]
    return (rho=rho, eta=eta, a=w.a, Z=w.Z, mu=mu)
end

function _temperature_derivative(T, rho, x, p)
    c = _prepare(_Dual(T, 1.0), x, p)
    return _at_eta(rho * c.cap, c).a.d
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), converged=false, message=message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT at fixed molar density. Zero density is supported
as the ideal-gas limit. Negative pressure on an unstable isotherm is a numerical
EOS result, not a failed density solve.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    c = _prepare(T, xx, p)
    eta = rho * c.cap
    isfinite(eta) && 0 <= eta < ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    w = _at_eta(eta, c)
    P = rho * R * T * w.Z
    A = R * T * w.a
    ok = isfinite(P) && isfinite(w.Z) && isfinite(A)
    return (
        P_Pa=P, Z=w.Z, Ares_J_mol=A, converged=ok,
        packing_fraction=eta,
        mechanically_stable=ok && _slope(eta, c) >= 0,
        message=ok ? "evaluated" : "nonfinite EOS result"
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest/highest mechanically stable density for vapor/liquid.
"stable" minimizes molar Gibbs energy over homogeneous density roots at the
specified composition. It is not a composition stability test or a flash.

Sres_J_mol_K is the fixed-density residual entropy used by the supplied
reference table. Sres_TP_J_mol_K additionally includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    mass = _masses(molar_mass_g_mol, length(xx))
    phase isa Union{AbstractString,Symbol} ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    branch = lowercase(String(phase))
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _prepare(T, xx, p)
    roots = _density_roots(T, P, c)
    isempty(roots) &&
        return _state_failure(length(xx), "no stable density root below close packing")
    index = if branch == "vapor"
        1
    elseif branch == "liquid"
        length(roots)
    else
        scores = [
            begin
                w = _at_eta(e, c)
                z = P * c.cap / (R * T * e)
                w.a + w.Z - 1 - log(z)
            end for e in roots
        ]
        argmin(scores)
    end
    eta = roots[index]
    rho = eta / c.cap
    w = _chemical(T, rho, xx, p, c)
    aT = _temperature_derivative(T, rho, xx, p)
    # Target-pressure Z avoids loss of significance in log(Z) for a dense
    # liquid whose positive pressure is very small relative to rho*R*T.
    Z = P / (rho * R * T)
    A = R * T * w.a
    H = R * T * (-T * aT + Z - 1)
    Sv = R * (-T * aT - w.a)
    Sp = Sv + R * log(Z)
    G = R * T * (w.a + Z - 1 - log(Z))
    lnphi = w.mu .+ (Z - w.Z - log(Z))
    pcalc = rho * R * T * w.Z
    err = pcalc - P
    ok = all(isfinite, (rho, Z, A, H, Sv, Sp, G)) &&
         all(isfinite, lnphi) &&
         abs(err) <= max(2.0e-7 * P, 2.0e-4)
    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(xx .* mass) / 1000,
        Z=Z, Ares_J_mol=A, Hres_J_mol=H,
        Sres_J_mol_K=Sv, Sres_TP_J_mol_K=Sp, Gres_J_mol=G,
        lnphi=lnphi, converged=ok,
        packing_fraction=eta, density_root_count=length(roots),
        P_calculated_Pa=pcalc, pressure_residual_Pa=err,
        message=ok ? "converged" : "pressure closure or finite-value check failed"
    )
end

# Fixed-composition coexistence. For a pure fluid this is saturation; for a
# mixture it is only an initial estimate for the full bubble equations.
function _saturation(T, c, geo=_geometry(c))
    length(geo.intervals) >= 2 || return nothing
    vapor = first(geo.intervals)
    liquid = last(geo.intervals)
    qlo = max(0.0, _qpressure(liquid[1], c), _qpressure(vapor[1], c))
    qhi = min(_qpressure(vapor[2], c), _qpressure(liquid[2], c))
    isfinite(qhi) && qhi > qlo && qhi > 0 || return nothing
    width = qhi - qlo
    hi = qhi - 1.0e-9 * width
    lo = qlo > 0 ? qlo + 1.0e-9 * width : hi * 1.0e-16
    0 < lo < hi || return nothing

    function difference(logq)
        q = exp(logq)
        ev = _root_interval(c, q, vapor)
        el = _root_interval(c, q, liquid)
        (ev === nothing || el === nothing || ev <= 0) && return NaN
        v = _at_eta(ev, c)
        l = _at_eta(el, c)
        return l.a + l.Z - v.a - v.Z + log(el / ev)
    end

    flo = difference(log(lo))
    fhi = difference(log(hi))
    if qlo == 0
        for unused in 1:7
            isfinite(flo) && isfinite(fhi) && _opposite(flo, fhi) && break
            lo *= 1.0e-16
            lo > 0 || return nothing
            flo = difference(log(lo))
        end
    end
    isfinite(flo) && isfinite(fhi) || return nothing
    logq = if flo == 0
        log(lo)
    elseif fhi == 0
        log(hi)
    elseif _opposite(flo, fhi)
        _bisect(difference, log(lo), log(hi))
    else
        return nothing
    end
    q = exp(logq)
    ev = _root_interval(c, q, vapor)
    el = _root_interval(c, q, liquid)
    (ev === nothing || el === nothing) && return nothing
    el > ev * (1 + 1.0e-5) || return nothing
    abs(difference(logq)) <= 2.0e-8 || return nothing
    return (P=q * R * T / c.cap, etaL=el, etaV=ev)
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

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message
    )
end

# Unknowns are log(rhoL), log(rhoV), log(y1/y2).
# Chemical potentials include log(rho*x), so negative trial pressures do not
# require logarithms of Z. Final solutions must have positive pressure.
function _bubble_eval(u, T, x, p, cL)
    all(isfinite, u) || return nothing
    maximum(abs, u) < 700 || return nothing
    rhoL = exp(u[1])
    rhoV = exp(u[2])
    rhoL > rhoV * (1 + 1.0e-5) || return nothing
    y = _fractions(u[3])
    all(v -> v > 0, y) || return nothing
    cV = _prepare(T, y, p)
    etaL = rhoL * cL.cap
    etaV = rhoV * cV.cap
    0 < etaL < ETA_MAX && 0 < etaV < ETA_MAX || return nothing
    l = _chemical(T, rhoL, x, p, cL)
    v = _chemical(T, rhoV, y, p, cV)
    qL = rhoL * l.Z
    qV = rhoV * v.Z
    scale = max(rhoV, 1.0e-8 * rhoL)
    residual = [
        (qL - qV) / scale,
        u[1] + log(x[1]) + l.mu[1] - u[2] - log(y[1]) - v.mu[1],
        u[1] + log(x[2]) + l.mu[2] - u[2] - log(y[2]) - v.mu[2]
    ]
    all(isfinite, residual) || return nothing
    return (
        residual=residual, l=l, v=v, y=y,
        PL=R * T * qL, PV=R * T * qV, cV=cV
    )
end

function _newton_bubble(seed, T, x, p, cL)
    u = copy(seed)
    for iteration in 1:100
        e = _bubble_eval(u, T, x, p, cL)
        e === nothing && return nothing
        r = e.residual
        mismatch = abs(e.PL - e.PV) / max(abs(e.PL), abs(e.PV), 1.0)
        if maximum(abs, r) < 2.0e-9 && mismatch < 2.0e-7
            return (evaluation=e, iterations=iteration)
        end
        J = zeros(3, 3)
        for j in 1:3
            h = 1.0e-5 * max(1.0, abs(u[j]))
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            ep = _bubble_eval(up, T, x, p, cL)
            em = _bubble_eval(um, T, x, p, cL)
            if ep !== nothing && em !== nothing
                J[:, j] = (ep.residual - em.residual) / (2 * h)
            elseif ep !== nothing
                J[:, j] = (ep.residual - r) / h
            elseif em !== nothing
                J[:, j] = (r - em.residual) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        merit = sum(abs2, r)
        isfinite(merit) || return nothing
        accepted = false
        for damping in (0.0, 1.0e-5, 1.0e-2, 1.0, 100.0)
            step = try
                if damping == 0
                    -(J \ r)
                else
                    H = transpose(J) * J
                    d = max.(diag(H), 1.0e-12)
                    -((H + damping * Diagonal(d)) \ (transpose(J) * r))
                end
            catch
                nothing
            end
            step === nothing && continue
            all(isfinite, step) || continue
            magnitude = maximum(abs, step)
            magnitude > 2.5 && (step .*= 2.5 / magnitude)
            alpha = 1.0
            for unused in 1:20
                trial = u + alpha * step
                et = _bubble_eval(trial, T, x, p, cL)
                if et !== nothing &&
                   sum(abs2, et.residual) < merit * (1 - 1.0e-4 * alpha)
                    u = trial
                    accepted = true
                    break
                end
                alpha /= 2
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _verify_bubble(result, T, x, p, cL, geoL)
    result === nothing && return nothing
    e = result.evaluation
    e.PL > 0 && e.PV > 0 || return nothing
    e.l.eta > e.v.eta || return nothing
    _slope(e.l.eta, cL) > 0 && _slope(e.v.eta, e.cV) > 0 || return nothing
    P = (e.PL + e.PV) / 2
    abs(e.PL - e.PV) <= max(2.0e-7 * P, 1.0e-5) || return nothing
    maximum(abs, e.residual[2:3]) <= 2.0e-8 || return nothing
    rl = _density_roots(T, P, cL; geometry=geoL)
    rv = _density_roots(T, P, e.cV)
    isempty(rl) && return nothing
    isempty(rv) && return nothing
    abs(last(rl) - e.l.eta) <= 2.0e-6 * e.l.eta || return nothing
    abs(first(rv) - e.v.eta) <= 2.0e-6 * e.v.eta || return nothing
    return (
        P_Pa=P, y_vapor=e.y ./ sum(e.y),
        rho_liquid_mol_m3=e.l.rho, rho_vapor_mol_m3=e.v.rho,
        converged=true, iterations=result.iterations,
        fugacity_log_residual=maximum(abs, e.residual[2:3]),
        pressure_residual_Pa=e.PL - e.PV,
        message="pressure and component fugacities converged"
    )
end

function _add_seed!(seeds, etaL, rhoV, y, T, p, cL)
    0 < etaL < ETA_MAX || return
    all(isfinite, y) && all(v -> v > 0, y) || return
    yy = y ./ sum(y)
    cV = _prepare(T, yy, p)
    rhoL = etaL / cL.cap
    isfinite(rhoV) && 0 < rhoV < rhoL / (1 + 1.0e-5) || return
    0 < rhoV * cV.cap < ETA_MAX || return
    seed = [log(rhoL), log(rhoV), log(yy[1]) - log(yy[2])]
    if all(s -> maximum(abs, s - seed) > 1.0e-7, seeds)
        push!(seeds, seed)
    end
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal bubble point from pressure equality and both component
chemical-potential equalities. Endpoint compositions use pure saturation.
Returns converged=false if a distinct, mechanically stable vapor/liquid pair
cannot be established by the bounded multistart search.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    length(p.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)
    cL = _prepare(T, x, p)
    geoL = _geometry(cL)
    sat = _saturation(T, cL, geoL)

    if any(iszero, x)
        sat === nothing &&
            return _bubble_failure("no distinct pure-component saturation pair found")
        rhoL = sat.etaL / cL.cap
        rhoV = sat.etaV / cL.cap
        PL = rhoL * R * T * _at_eta(sat.etaL, cL).Z
        PV = rhoV * R * T * _at_eta(sat.etaV, cL).Z
        ok = abs(PL - sat.P) <= max(2.0e-7 * sat.P, 2.0e-4) &&
             abs(PV - sat.P) <= max(2.0e-7 * sat.P, 2.0e-4)
        ok || return _bubble_failure("pure saturation pressure closure failed")
        return (
            P_Pa=sat.P, y_vapor=copy(x),
            rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
            converged=true, pressure_residual_Pa=PL - PV,
            message="pure-component endpoint saturation converged"
        )
    end

    seeds = Vector{Vector{Float64}}()
    etas = Float64[]
    if sat !== nothing
        push!(etas, sat.etaL)
        _add_seed!(seeds, sat.etaL, sat.etaV / cL.cap, x, T, p, cL)
    end
    if !isempty(geoL.intervals)
        interval = last(geoL.intervals)
        ezero = _root_interval(cL, 0.0, interval)
        if ezero !== nothing && ezero > 0.02
            push!(etas, ezero)
        end
    end
    append!(etas, [0.40, 0.32, 0.48, 0.24, 0.56, 0.16])

    # Ideal-vapor estimates of each liquid component's fugacity provide
    # parameterized seeds without compound names or critical-property tables.
    for etaL in etas
        rhoL = etaL / cL.cap
        l = _chemical(T, rhoL, x, p, cL)
        lw = [log(x[i]) + l.mu[i] for i in 1:2]
        all(isfinite, lw) || continue
        top = maximum(lw)
        lsum = top + log(sum(exp.(lw .- top)))
        y = exp.(lw .- lsum)
        logrv = clamp(log(rhoL) + lsum, log(rhoL) - 45, log(0.65 * rhoL))
        rhoV = exp(logrv)
        _add_seed!(seeds, etaL, rhoV, y, T, p, cL)
        _add_seed!(seeds, etaL, 0.3 * rhoV, y, T, p, cL)
        _add_seed!(seeds, etaL, min(3 * rhoV, 0.8 * rhoL), y, T, p, cL)
    end

    for seed in seeds
        result = _newton_bubble(seed, T, x, p, cL)
        verified = _verify_bubble(result, T, x, p, cL, geoL)
        verified === nothing || return verified
    end

    # Additional deterministic starts cover strongly nonideal and
    # near-critical cases where the ideal-vapor estimate is inadequate.
    empty!(seeds)
    contrast = (p.m[2] * p.epsilon[2] - p.m[1] * p.epsilon[1]) / T
    logitx = log(x[1]) - log(x[2])
    ys = [
        _fractions(logitx + 3 * contrast),
        _fractions(logitx + 6 * contrast),
        copy(x), [0.5, 0.5], [0.99, 0.01], [0.01, 0.99],
        [0.9, 0.1], [0.1, 0.9]
    ]
    for y in ys
        cV = _prepare(T, y, p)
        for etaL in (0.35, 0.48, 0.24, 0.15)
            for etaV in (0.002, 0.025, 0.09)
                _add_seed!(seeds, etaL, etaV / cV.cap, y, T, p, cL)
            end
        end
    end
    for seed in seeds
        result = _newton_bubble(seed, T, x, p, cL)
        verified = _verify_bubble(result, T, x, p, cL, geoL)
        verified === nothing || return verified
    end
    return _bubble_failure(
        "no distinct bubble point converged; the state may be single-phase, " *
        "near critical, outside the packing domain, or numerically unresolved"
    )
end

end