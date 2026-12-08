module StandalonePCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const _NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const _ETA_LIMIT = pi / (3.0 * sqrt(2.0))
const _ETA_SEARCH = _ETA_LIMIT * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1; tuple indices correspond to powers 0:6.
const _A0 = (0.9105631445, 0.6361281449, 2.6861347891,
             -26.547362491, 97.759208784, -159.59154087, 91.297774084)
const _A1 = (-0.3084016918, 0.1860531159, -2.5030047259,
             21.419793629, -65.255885330, 83.318680481, -33.746922930)
const _A2 = (-0.0906148351, 0.4527842806, 0.5962700728,
             -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368)
const _B0 = (0.7240946941, 2.2382791861, -4.0025849485,
             -21.003576815, 26.855641363, 206.55133841, -355.60235612)
const _B1 = (-0.5755498075, 0.6995095521, 3.8925673390,
             -17.215471648, 192.67226447, -161.82646165, -165.20769346)
const _B2 = (0.0976883116, -0.2557574982, -9.1558561530,
             20.642075974, -38.804430052, 93.626774077, -29.666905585)

# First derivatives and diagonal second derivatives. Mixed second derivatives
# are unnecessary for the required properties and pressure turning points.
struct _Jet{N} <: Number
    v::Float64
    g::NTuple{N,Float64}
    h::NTuple{N,Float64}
end

function _seed(v::Real, ::Val{N}, axis::Integer) where {N}
    _Jet{N}(Float64(v),
            ntuple(i -> i == axis ? 1.0 : 0.0, Val(N)),
            ntuple(i -> 0.0, Val(N)))
end

_value(v::Real) = Float64(v)
_value(v::_Jet) = v.v

Base.zero(::Type{_Jet{N}}) where {N} =
    _Jet{N}(0.0, ntuple(i -> 0.0, Val(N)), ntuple(i -> 0.0, Val(N)))
Base.zero(a::_Jet{N}) where {N} = zero(_Jet{N})
Base.one(::Type{_Jet{N}}) where {N} =
    _Jet{N}(1.0, ntuple(i -> 0.0, Val(N)), ntuple(i -> 0.0, Val(N)))
Base.one(a::_Jet{N}) where {N} = one(_Jet{N})

function Base.:+(a::_Jet{N}, b::_Jet{N}) where {N}
    _Jet{N}(a.v + b.v,
            ntuple(i -> a.g[i] + b.g[i], Val(N)),
            ntuple(i -> a.h[i] + b.h[i], Val(N)))
end
Base.:+(a::_Jet{N}, b::Real) where {N} =
    _Jet{N}(a.v + Float64(b), a.g, a.h)
Base.:+(a::Real, b::_Jet) = b + a

function Base.:-(a::_Jet{N}) where {N}
    _Jet{N}(-a.v, ntuple(i -> -a.g[i], Val(N)),
            ntuple(i -> -a.h[i], Val(N)))
end
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::_Jet) = a + (-b)

function Base.:*(a::_Jet{N}, b::_Jet{N}) where {N}
    _Jet{N}(a.v * b.v,
            ntuple(i -> a.g[i] * b.v + a.v * b.g[i], Val(N)),
            ntuple(i -> a.h[i] * b.v + 2.0 * a.g[i] * b.g[i] +
                         a.v * b.h[i], Val(N)))
end
function Base.:*(a::_Jet{N}, b::Real) where {N}
    t = Float64(b)
    _Jet{N}(a.v * t, ntuple(i -> a.g[i] * t, Val(N)),
            ntuple(i -> a.h[i] * t, Val(N)))
end
Base.:*(a::Real, b::_Jet) = b * a

function Base.inv(a::_Jet{N}) where {N}
    t = 1.0 / a.v
    _Jet{N}(t,
            ntuple(i -> -a.g[i] * t^2, Val(N)),
            ntuple(i -> 2.0 * a.g[i]^2 * t^3 - a.h[i] * t^2, Val(N)))
end
Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * (1.0 / Float64(b))
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet{N}, n::Integer) where {N}
    n == 0 && return one(a)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    t1 = n * a.v^(n - 1)
    t2 = n * (n - 1) * a.v^(n - 2)
    _Jet{N}(a.v^n,
            ntuple(i -> t1 * a.g[i], Val(N)),
            ntuple(i -> t1 * a.h[i] + t2 * a.g[i]^2, Val(N)))
end

function Base.exp(a::_Jet{N}) where {N}
    t = exp(a.v)
    _Jet{N}(t, ntuple(i -> t * a.g[i], Val(N)),
            ntuple(i -> t * (a.h[i] + a.g[i]^2), Val(N)))
end
function Base.log(a::_Jet{N}) where {N}
    t = 1.0 / a.v
    _Jet{N}(log(a.v), ntuple(i -> a.g[i] * t, Val(N)),
            ntuple(i -> a.h[i] * t - a.g[i]^2 * t^2, Val(N)))
end
function Base.log1p(a::_Jet{N}) where {N}
    t = 1.0 / (1.0 + a.v)
    _Jet{N}(log1p(a.v), ntuple(i -> a.g[i] * t, Val(N)),
            ntuple(i -> a.h[i] * t - a.g[i]^2 * t^2, Val(N)))
end

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _scalar(v, label)
    t = try
        Float64(v)
    catch
        throw(ArgumentError("$label must be a real scalar"))
    end
    isfinite(t) || throw(ArgumentError("$label must be finite"))
    t
end

function _positive_scalar(v, label)
    t = _scalar(v, label)
    t > 0.0 || throw(ArgumentError("$label must be positive"))
    t
end

function _vector(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    t = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$label must contain real numbers"))
    end
    all(isfinite, t) || throw(ArgumentError("$label must contain finite values"))
    t
end

function _validated(T, x, m, sigma, epsilon, kij)
    temp = _positive_scalar(T, "temperature")
    xx = _vector(x, "composition")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(DimensionMismatch("one or two components are required"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("all component vectors must have the same length"))
    all(t -> t > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("composition must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one"))
    xx ./= sx
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            t = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = t
            kk[j, i] = t
        end
    end
    temp, xx, _Model(mm, ss, ee, kk)
end

function _masses(v, n)
    t = _vector(v, "molar_mass_g_mol")
    length(t) == n || throw(DimensionMismatch("molar mass vector has wrong length"))
    all(a -> a > 0.0, t) || throw(ArgumentError("molar masses must be positive"))
    t
end

# Preparation works with Float64 or seeded Jets. Composition derivatives are
# unconstrained here: no normalization is performed inside the Helmholtz kernel.
function _prepare(T, x, p::_Model)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    z = zero(T + x[1])
    q0 = z
    q1 = z
    q2 = z
    q3 = z
    for i in 1:n
        w = x[i] * p.m[i]
        q0 += w
        q1 += w * d[i]
        q2 += w * d[i]^2
        q3 += w * d[i]^3
    end
    f1 = (q0 - 1.0) / q0
    f2 = f1 * (q0 - 2.0) / q0
    a = ntuple(i -> _A0[i] + f1 * _A1[i] + f2 * _A2[i], 7)
    b = ntuple(i -> _B0[i] + f1 * _B1[i] + f2 * _B2[i], 7)
    S1 = z
    S2 = z
    for i in 1:n, j in 1:n
        sij = 0.5 * p.sigma[i] + 0.5 * p.sigma[j]
        eij = (sqrt(p.epsilon[i]) * sqrt(p.epsilon[j])) *
              (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        S1 += w * eij
        S2 += w * eij^2
    end
    (mbar=q0, q3=q3,
     bhs=(q1 / q0) * (q2 / q3),
     chs=(q2 / q3)^2 * (q2 / q0),
     z2ratio=q2 / q3,
     d=d, weights=[x[i] * (p.m[i] - 1.0) for i in 1:n],
     a=a, b=b, S1=S1, S2=S2,
     factor=(pi / 6.0) * _NUMBER_DENSITY_FACTOR * q3)
end

function _context_finite(c)
    all(t -> isfinite(_value(t)),
        (c.mbar, c.q3, c.bhs, c.chs, c.z2ratio, c.factor,
         c.S1, c.S2, c.a..., c.b..., c.d..., c.weights...)) &&
        _value(c.mbar) > 0.0 && _value(c.q3) > 0.0 && _value(c.factor) > 0.0
end

function _poly(t, coefficients)
    v = coefficients[end]
    for i in (length(coefficients) - 1):-1:1
        v = v * t + coefficients[i]
    end
    v
end

# Reduced residual Helmholtz energy Ares/(N k T).
# Factored moment ratios remove all divisions by number density and eta.
function _energy(eta, c)
    u = 1.0 - eta
    hs = 3.0 * c.bhs * eta / u +
         c.chs * eta / u^2 +
         (c.chs - 1.0) * log1p(-eta)
    hc = c.mbar * hs
    z2 = eta * c.z2ratio
    for i in eachindex(c.d)
        dh = 0.5 * c.d[i]
        gm1 = eta / u + 3.0 * dh * z2 / u^2 +
              2.0 * dh^2 * z2^2 / u^3
        hc -= c.weights[i] * log1p(gm1)
    end
    I1 = _poly(eta, c.a)
    I2 = _poly(eta, c.b)
    denominator = 1.0 +
        c.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - c.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u^2 * (2.0 - eta)^2)
    C1 = 1.0 / denominator
    dispersion = -12.0 * eta / c.q3 * I1 * c.S1 -
                  6.0 * eta / c.q3 * c.mbar * C1 * I2 * c.S2
    hc + dispersion
end

function _all_jet(T, rho, x, p)
    n = length(x)
    axes = Val(n + 2)
    tj = _seed(T, axes, 1)
    rj = _seed(rho, axes, 2)
    xj = [_seed(x[i], axes, i + 2) for i in 1:n]
    c = _prepare(tj, xj, p)
    _energy(rj * c.factor, c)
end

function _properties(T, rho, x, p; Z_override=nothing)
    a = _all_jet(T, rho, x, p)
    isfinite(a.v) && all(isfinite, a.g) || return nothing
    Zdensity = 1.0 + rho * a.g[2]
    Z = Z_override === nothing ? Zdensity : Float64(Z_override)
    isfinite(Z) && Z > 0.0 || return nothing
    projection = sum(x[i] * a.g[i + 2] for i in eachindex(x))
    lnphi = [a.v + Z - 1.0 + a.g[i + 2] - projection - log(Z)
             for i in eachindex(x)]
    A = R * T * a.v
    H = R * T * (-T * a.g[1] + Z - 1.0)
    S = -R * (a.v + T * a.g[1])
    STP = S + R * log(Z)
    G = R * T * (a.v + Z - 1.0 - log(Z))
    all(isfinite, lnphi) && all(isfinite, (A, H, S, STP, G)) || return nothing
    (Z=Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
     Sres_TP_J_mol_K=STP, Gres_J_mol=G, lnphi=lnphi)
end

function _pressure_at_eta(eta, T, c)
    a = _energy(_seed(eta, Val(1), 1), c)
    Z = 1.0 + eta * a.g[1]
    D = 1.0 + 2.0 * eta * a.g[1] + eta^2 * a.h[1]
    P = R * T * (eta / c.factor) * Z
    (eta=Float64(eta), P=P, Z=Z, a=a.v, D=D)
end

_point_finite(t) = all(isfinite, (t.eta, t.P, t.Z, t.a, t.D))
_opposite(a, b) = (a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0)

# The roundoff term permits dense roots at pressures where cancellation in Z
# prevents an arbitrarily small relative pressure residual.
_ptol(T, rho, P) =
    max(2.0e-10 * P, 64.0 * eps(Float64) * R * T * abs(rho), 4.0 * eps(P))

function _turning_point(lo, hi, T, c)
    dl = _pressure_at_eta(lo, T, c).D
    for iteration in 1:120
        mid = 0.5 * lo + 0.5 * hi
        (mid == lo || mid == hi) && return mid
        dm = _pressure_at_eta(mid, T, c).D
        dm == 0.0 && return mid
        if _opposite(dl, dm)
            hi = mid
        else
            lo = mid
            dl = dm
        end
        hi - lo <= 2.0e-13 * max(abs(mid), 1.0e-280) &&
            return 0.5 * lo + 0.5 * hi
    end
    0.5 * lo + 0.5 * hi
end

function _curve(T, x, p; pressure_hint=0.0)
    c = _prepare(T, x, p)
    _context_finite(c) || return nothing
    hint = pressure_hint > 0.0 ? pressure_hint * c.factor / (R * T) : 0.01
    isfinite(hint) && hint > 0.0 || (hint = 0.01)
    lo = min(1.0e-12, max(hint * 1.0e-6, 1.0e-280))
    grid = Float64[0.0]
    for i in 0:159
        push!(grid, exp(log(lo) + (log(0.04) - log(lo)) * (i / 159.0)))
    end
    for i in 0:720
        push!(grid, 0.04 + (_ETA_SEARCH - 0.04) * (i / 720.0))
    end
    for multiplier in (0.1, 0.3, 0.7, 1.0, 1.3, 2.0, 5.0)
        e = hint * multiplier
        isfinite(e) && 0.0 < e < _ETA_SEARCH && push!(grid, e)
    end
    grid = sort!(unique(grid))
    points = [_pressure_at_eta(e, T, c) for e in grid]
    all(_point_finite, points) || return nothing
    turns = NamedTuple[]
    for i in 1:(length(points) - 1)
        a = points[i]
        b = points[i + 1]
        if _opposite(a.D, b.D)
            e = _turning_point(a.eta, b.eta, T, c)
            pt = _pressure_at_eta(e, T, c)
            kind = a.D > 0.0 ? :maximum : :minimum
            push!(turns, (point=pt, kind=kind))
        end
    end
    for i in 2:(length(points) - 1)
        if points[i].D == 0.0 &&
           _opposite(points[i - 1].D, points[i + 1].D)
            kind = points[i - 1].D > 0.0 ? :maximum : :minimum
            push!(turns, (point=points[i], kind=kind))
        end
    end
    sort!(turns; by=t -> t.point.eta)
    for t in turns
        _point_finite(t.point) || return nothing
        push!(points, t.point)
    end
    sort!(points; by=t -> t.eta)
    (T=T, c=c, points=points, turns=turns)
end

function _root_between(curve, P, left, right)
    lo = left.eta
    hi = right.eta
    fl = left.P - P
    fraction = (P - left.P) / (right.P - left.P)
    eta = lo + clamp(fraction, 0.05, 0.95) * (hi - lo)
    pt = left
    for iteration in 1:120
        pt = _pressure_at_eta(eta, curve.T, curve.c)
        _point_finite(pt) || return nothing
        f = pt.P - P
        rho = eta / curve.c.factor
        abs(f) <= _ptol(curve.T, rho, P) && return pt
        if _opposite(fl, f)
            hi = eta
        else
            lo = eta
            fl = f
        end
        slope = R * curve.T / curve.c.factor * pt.D
        candidate = eta - f / slope
        width = hi - lo
        if !(isfinite(candidate) && lo + 0.02 * width < candidate <
             hi - 0.02 * width)
            candidate = 0.5 * lo + 0.5 * hi
        end
        candidate == eta && break
        eta = candidate
    end
    rho = pt.eta / curve.c.factor
    abs(pt.P - P) <= 8.0 * _ptol(curve.T, rho, P) ? pt : nothing
end

function _roots(curve, P)
    roots = similar(curve.points, 0)
    points = curve.points
    for i in eachindex(points)
        pt = points[i]
        rho = pt.eta / curve.c.factor
        if pt.eta > 0.0 && abs(pt.P - P) <= _ptol(curve.T, rho, P)
            push!(roots, pt)
        end
        if i < length(points)
            right = points[i + 1]
            if right.eta > pt.eta && _opposite(pt.P - P, right.P - P)
                root = _root_between(curve, P, pt, right)
                root === nothing || push!(roots, root)
            end
        end
    end
    filter!(t -> t.eta > 0.0 && _point_finite(t) && t.D >= -1.0e-9 &&
                 abs(t.P - P) <=
                 8.0 * _ptol(curve.T, t.eta / curve.c.factor, P), roots)
    sort!(roots; by=t -> t.eta)
    distinct = similar(roots, 0)
    for root in roots
        if isempty(distinct) ||
           abs(root.eta - distinct[end].eta) >
           1.0e-9 * max(root.eta, distinct[end].eta, 1.0e-280)
            push!(distinct, root)
        end
    end
    distinct
end

function _point_g(pt, curve, P)
    rho = pt.eta / curve.c.factor
    Z = P / (R * curve.T * rho)
    pt.a + Z - 1.0 - log(Z)
end

function _state_failure(n, reason)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
     lnphi=fill(NaN, n), converged=false, reason=reason)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous state. Phase is "stable", "vapor", or "liquid".
Sres_J_mol_K uses the ideal-gas reference at the same T and molar density.
Sres_TP_J_mol_K additionally includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _validated(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive_scalar(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    curve = _curve(T, xx, p; pressure_hint=P)
    curve === nothing &&
        return _state_failure(length(xx), "nonfinite pressure curve")
    roots = _roots(curve, P)
    isempty(roots) &&
        return _state_failure(length(xx), "no mechanically admissible density root")
    root = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        roots[argmin([_point_g(t, curve, P) for t in roots])]
    end
    rho = root.eta / curve.c.factor
    # Enforce the specified pressure in Z after root convergence. This avoids
    # losing log(Z) accuracy at very low pressures on dense liquid branches.
    Z = P / (R * T * rho)
    props = _properties(T, rho, xx, p; Z_override=Z)
    props === nothing &&
        return _state_failure(length(xx), "nonfinite thermodynamic properties")
    (rho_mol_m3=rho, rho_mass_kg_m3=rho * sum(xx .* masses) / 1000.0,
     Z=props.Z, Ares_J_mol=props.Ares_J_mol,
     Hres_J_mol=props.Hres_J_mol, Sres_J_mol_K=props.Sres_J_mol_K,
     Sres_TP_J_mol_K=props.Sres_TP_J_mol_K,
     Gres_J_mol=props.Gres_J_mol, lnphi=props.lnphi,
     converged=true, reason="ok")
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the EOS at fixed molar density. Zero density is supported.
Negative calculated pressure is returned for valid fixed-density EOS points.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _validated(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _scalar(rho_mol_m3, "molar density")
    rho >= 0.0 || throw(ArgumentError("molar density must be nonnegative"))
    c = _prepare(T, xx, p)
    _context_finite(c) ||
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    eta = rho * c.factor
    isfinite(eta) ||
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    eta < _ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    pt = _pressure_at_eta(eta, T, c)
    _point_finite(pt) ||
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    A = R * T * pt.a
    isfinite(A) ||
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    (P_Pa=pt.P, Z=pt.Z, Ares_J_mol=A, converged=true)
end

function _phase_pair(curve, P)
    roots = _roots(curve, P)
    length(roots) >= 2 || return nothing
    vapor = first(roots)
    liquid = last(roots)
    liquid.eta > vapor.eta * (1.0 + 1.0e-6) || return nothing
    delta = _point_g(liquid, curve, P) - _point_g(vapor, curve, P)
    isfinite(delta) || return nothing
    (liquid=liquid, vapor=vapor, delta=delta)
end

_sat_result(curve, P, pair) =
    (P=P, rhol=pair.liquid.eta / curve.c.factor,
     rhov=pair.vapor.eta / curve.c.factor)

# Pure saturation is obtained from equality of Gibbs energies of two roots,
# bounded by consecutive pressure maxima and minima.
function _pure_saturation(curve)
    curve === nothing && return nothing
    turns = curve.turns
    length(turns) >= 2 || return nothing
    for i in 1:(length(turns) - 1)
        turns[i].kind == :maximum || continue
        turns[i + 1].kind == :minimum || continue
        pmax = turns[i].point.P
        pmin = turns[i + 1].point.P
        pmax > 0.0 && pmax > pmin || continue
        span = pmax - max(0.0, pmin)
        margin = max(span * 1.0e-7, pmax * 1.0e-13)
        hi = pmax - margin
        lo = pmin > 0.0 ? pmin + margin : hi * 1.0e-6
        0.0 < lo < hi || continue
        ph = _phase_pair(curve, hi)
        pl = _phase_pair(curve, lo)
        ph === nothing && continue
        pl === nothing && continue
        if pmin <= 0.0
            for attempt in 1:30
                pl.delta >= 0.0 && break
                lo *= 1.0e-6
                lo > 0.0 || break
                pl = _phase_pair(curve, lo)
                pl === nothing && break
            end
        end
        pl === nothing && continue
        abs(pl.delta) <= 1.0e-9 && return _sat_result(curve, lo, pl)
        abs(ph.delta) <= 1.0e-9 && return _sat_result(curve, hi, ph)
        _opposite(pl.delta, ph.delta) || continue
        l = log(lo)
        h = log(hi)
        fl = pl.delta
        last_pair = pl
        last_P = lo
        for iteration in 1:120
            mid = 0.5 * l + 0.5 * h
            P = exp(mid)
            pair = _phase_pair(curve, P)
            pair === nothing && break
            last_pair = pair
            last_P = P
            abs(pair.delta) <= 1.0e-9 &&
                return _sat_result(curve, P, pair)
            if _opposite(fl, pair.delta)
                h = mid
            else
                l = mid
                fl = pair.delta
            end
            h - l <= 2.0e-11 && break
        end
        abs(last_pair.delta) <= 1.0e-7 &&
            return _sat_result(curve, last_P, last_pair)
    end
    nothing
end

function _submodel(p, i)
    _Model([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

function _logistic_pair(v)
    if v >= 0.0
        t = exp(-v)
        [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(v)
        [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _bubble_eval(lp, v, liquid_curve, T, x, p)
    isfinite(lp) && isfinite(v) || return nothing
    -650.0 <= lp <= 650.0 || return nothing
    P = exp(lp)
    y = _logistic_pair(v)
    all(t -> isfinite(t) && t > 0.0, y) || return nothing
    lr = _roots(liquid_curve, P)
    isempty(lr) && return nothing
    vapor_curve = _curve(T, y, p; pressure_hint=P)
    vapor_curve === nothing && return nothing
    vr = _roots(vapor_curve, P)
    isempty(vr) && return nothing
    l = last(lr)
    g = first(vr)
    rhol = l.eta / liquid_curve.c.factor
    rhov = g.eta / vapor_curve.c.factor
    # Densities at different compositions need not share a molar-density order.
    abs(rhol - rhov) > 1.0e-6 * max(rhol, rhov) || return nothing
    liquid = _properties(T, rhol, x, p; Z_override=P / (R * T * rhol))
    vapor = _properties(T, rhov, y, p; Z_override=P / (R * T * rhov))
    liquid === nothing && return nothing
    vapor === nothing && return nothing
    f = ntuple(i -> log(x[i]) + liquid.lnphi[i] -
                    log(y[i]) - vapor.lnphi[i], 2)
    all(isfinite, f) || return nothing
    (P=P, y=y, rhol=rhol, rhov=rhov, f=f)
end

_norm_residual(t) = max(abs(t.f[1]), abs(t.f[2]))

function _derivative_column(plus, minus, base, h)
    if plus !== nothing && minus !== nothing
        return ntuple(i -> (plus.f[i] - minus.f[i]) / (2.0 * h), 2)
    elseif plus !== nothing
        return ntuple(i -> (plus.f[i] - base.f[i]) / h, 2)
    elseif minus !== nothing
        return ntuple(i -> (base.f[i] - minus.f[i]) / h, 2)
    end
    nothing
end

function _logsumexp(a, b)
    t = max(a, b)
    t + log(exp(a - t) + exp(b - t))
end

function _solve_bubble_seed(lp, v, liquid_curve, T, x, p)
    current = _bubble_eval(lp, v, liquid_curve, T, x, p)
    current === nothing && return nothing
    for iteration in 1:50
        err = _norm_residual(current)
        err <= 2.0e-8 && return current
        h = 1.0e-4
        pc = _derivative_column(
            _bubble_eval(lp + h, v, liquid_curve, T, x, p),
            _bubble_eval(lp - h, v, liquid_curve, T, x, p), current, h)
        vc = _derivative_column(
            _bubble_eval(lp, v + h, liquid_curve, T, x, p),
            _bubble_eval(lp, v - h, liquid_curve, T, x, p), current, h)
        proposals = Tuple{Float64,Float64}[]
        if pc !== nothing && vc !== nothing
            j11, j21 = pc
            j12, j22 = vc
            det = j11 * j22 - j12 * j21
            scale = max(abs(j11 * j22), abs(j12 * j21), 1.0e-30)
            if isfinite(det) && abs(det) > 1.0e-11 * scale
                f1, f2 = current.f
                dp = (-j22 * f1 + j12 * f2) / det
                dv = (j21 * f1 - j11 * f2) / det
                isfinite(dp) && isfinite(dv) && push!(proposals, (dp, dv))
            end
        end
        # Fugacity iteration is also available when Newton's Jacobian is singular.
        f1, f2 = current.f
        dp = _logsumexp(log(current.y[1]) + f1,
                        log(current.y[2]) + f2)
        dv = f1 - f2
        push!(proposals, (dp, dv))
        accepted = false
        for proposal in proposals
            dp, dv = proposal
            scale = max(1.0, abs(dp) / 2.0, abs(dv) / 4.0)
            dp /= scale
            dv /= scale
            for backtrack in 0:11
                alpha = 2.0^(-backtrack)
                next_lp = clamp(lp + alpha * dp, -650.0, 650.0)
                next_v = clamp(v + alpha * dv, -35.0, 35.0)
                trial = _bubble_eval(next_lp, next_v, liquid_curve, T, x, p)
                if trial !== nothing &&
                   (_norm_residual(trial) < err * (1.0 - 1.0e-4 * alpha) ||
                    _norm_residual(trial) <= 2.0e-8)
                    lp = next_lp
                    v = next_v
                    current = trial
                    accepted = true
                    break
                end
            end
            accepted && break
        end
        accepted || return nothing
    end
    _norm_residual(current) <= 2.0e-8 ? current : nothing
end

function _bubble_failure(n, reason)
    (P_Pa=NaN, y_vapor=fill(NaN, n),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, reason=reason)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point. Pure endpoints and one-component saturation
are supported. No result is marked converged without separated density roots
and matched fugacities.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _validated(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    n = length(x)
    _masses(molar_mass_g_mol, n)
    if n == 1 || any(t -> t == 0.0, x)
        i = argmax(x)
        pure = _submodel(p, i)
        sat = _pure_saturation(_curve(T, [1.0], pure))
        sat === nothing &&
            return _bubble_failure(n, "pure-component saturation not found")
        y = zeros(n)
        y[i] = 1.0
        return (P_Pa=sat.P, y_vapor=y,
                rho_liquid_mol_m3=sat.rhol,
                rho_vapor_mol_m3=sat.rhov,
                converged=true, reason="ok")
    end
    liquid_curve = _curve(T, x, p)
    liquid_curve === nothing &&
        return _bubble_failure(n, "nonfinite liquid pressure curve")
    sats = [_pure_saturation(_curve(T, [1.0], _submodel(p, i))) for i in 1:2]
    pressures = Float64[]
    vapor_guesses = Float64[]
    if all(t -> t !== nothing, sats)
        ideal_P = x[1] * sats[1].P + x[2] * sats[2].P
        push!(pressures, ideal_P)
        push!(vapor_guesses, log(x[1] * sats[1].P) -
                             log(x[2] * sats[2].P))
    end
    for i in 1:2
        sats[i] === nothing || push!(pressures, sats[i].P)
    end
    base = log(x[1]) - log(x[2])
    enrichment = 2.0 * (p.m[2] * p.epsilon[2] -
                        p.m[1] * p.epsilon[1]) / T
    append!(vapor_guesses, (base + enrichment, base, 0.0, base + 5.0, base - 5.0))
    characteristic = R * T / liquid_curve.c.factor
    for f in (1.0e-10, 1.0e-7, 1.0e-5, 1.0e-3,
              0.01, 0.03, 0.1, 0.3, 1.0, 3.0)
        push!(pressures, characteristic * f)
    end
    pressures = unique(filter(t -> isfinite(t) && t > 0.0, pressures))
    vapor_guesses = unique(clamp.(vapor_guesses, -32.0, 32.0))
    for P in pressures, v in vapor_guesses
        result = _solve_bubble_seed(log(P), v, liquid_curve, T, x, p)
        if result !== nothing
            y = result.y ./ sum(result.y)
            return (P_Pa=result.P, y_vapor=y,
                    rho_liquid_mol_m3=result.rhol,
                    rho_vapor_mol_m3=result.rhov,
                    converged=true, reason="ok")
        end
    end
    _bubble_failure(n, "no separated bubble point satisfied the fugacity equations")
end

end