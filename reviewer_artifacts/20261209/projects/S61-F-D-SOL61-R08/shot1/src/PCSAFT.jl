module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R

const R = 8.31446261815324
const N_AV = 6.02214076e23
const K_B = R / N_AV
const NUMBER_DENSITY_FACTOR = N_AV * 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0))
const ETA_SEARCH_MAX = ETA_LIMIT * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1, ordered by polynomial power 0:6.
const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
)

# First derivatives in four directions, and the second derivative in
# direction 1. Direction 1 is log molecular density; directions 2:4
# are temperature and the two independent mole fractions.
struct _Jet
    v::Float64
    d::NTuple{4,Float64}
    dd::Float64
end

_Jet(v::Real) = _Jet(Float64(v), (0.0, 0.0, 0.0, 0.0), 0.0)

function _seed(v::Float64, direction::Int; logarithmic::Bool=false)
    dv = logarithmic ? v : 1.0
    ds = ntuple(i -> i == direction ? dv : 0.0, 4)
    dd = logarithmic && direction == 1 ? v : 0.0
    return _Jet(v, ds, dd)
end

_value(x::Real) = Float64(x)
_value(x::_Jet) = x.v

function _unary(a::_Jet, v::Float64, fp::Float64, fpp::Float64)
    return _Jet(v, ntuple(i -> fp * a.d[i], 4),
                fp * a.dd + fpp * a.d[1]^2)
end

Base.:+(a::_Jet, b::_Jet) =
    _Jet(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], 4), a.dd + b.dd)
Base.:+(a::_Jet, b::Real) =
    _Jet(a.v + Float64(b), a.d, a.dd)
Base.:+(a::Real, b::_Jet) = b + a
Base.:-(a::_Jet) =
    _Jet(-a.v, ntuple(i -> -a.d[i], 4), -a.dd)
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::_Jet) = Float64(a) + (-b)

function Base.:*(a::_Jet, b::_Jet)
    return _Jet(
        a.v * b.v,
        ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4),
        a.dd * b.v + 2.0 * a.d[1] * b.d[1] + a.v * b.dd
    )
end

Base.:*(a::_Jet, b::Real) =
    _Jet(a.v * Float64(b), ntuple(i -> a.d[i] * Float64(b), 4),
         a.dd * Float64(b))
Base.:*(a::Real, b::_Jet) = b * a

function Base.inv(a::_Jet)
    iv = inv(a.v)
    return _unary(a, iv, -iv^2, 2.0 * iv^3)
end

Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::_Jet) = Float64(a) * inv(b)

function Base.:^(a::_Jet, n::Integer)
    if n == 0
        return _Jet(1.0)
    elseif n == 1
        return a
    end
    v = a.v^n
    fp = n * a.v^(n - 1)
    fpp = n * (n - 1) * a.v^(n - 2)
    return _unary(a, v, fp, fpp)
end

function Base.exp(a::_Jet)
    v = exp(a.v)
    return _unary(a, v, v, v)
end

Base.log(a::_Jet) =
    _unary(a, log(a.v), inv(a.v), -inv(a.v)^2)

function Base.log1p(a::_Jet)
    iv = inv(1.0 + a.v)
    return _unary(a, log1p(a.v), iv, -iv^2)
end

struct _Model
    n::Int
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    w1::Matrix{Float64}
    w2::Matrix{Float64}
end

function _vector(v, name::String)
    if !(v isa AbstractVector || v isa Tuple)
        throw(ArgumentError("$name must be a vector or tuple of real numbers"))
    end
    all(q -> q isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    out = [Float64(q) for q in v]
    all(isfinite, out) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return out
end

function _positive_scalar(v, name::String)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    z = Float64(v)
    isfinite(z) && z > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _composition(v, n::Int)
    x = _vector(v, "composition")
    length(x) == n ||
        throw(ArgumentError("composition length must equal the component count"))
    all(q -> q >= 0.0, x) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(x)
    isfinite(s) && s > 0.0 ||
        throw(ArgumentError("composition must have a positive finite sum"))
    abs(s - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return x ./ s
end

function _masses(v, n::Int)
    mm = _vector(v, "molar_mass_g_mol")
    length(mm) == n ||
        throw(ArgumentError("molar-mass length must equal the component count"))
    all(q -> q > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    return mm
end

function _model(m_input, sigma_input, epsilon_input, kij)
    m = _vector(m_input, "m")
    n = length(m)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    sigma = _vector(sigma_input, "sigma_A")
    epsilon = _vector(epsilon_input, "epsilon_K")
    length(sigma) == n && length(epsilon) == n ||
        throw(ArgumentError("parameter vectors must have equal lengths"))
    all(q -> q > 0.0, m) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(q -> q > 0.0, sigma) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(q -> q > 0.0, epsilon) ||
        throw(ArgumentError("epsilon/k values must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    all(q -> q isa Real && isfinite(Float64(q)), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    for i in 1:n
        abs(Float64(kij[i, i])) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in 1:n
            isapprox(Float64(kij[i, j]), Float64(kij[j, i]);
                     atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    w1 = zeros(Float64, n, n)
    w2 = zeros(Float64, n, n)
    for i in 1:n, j in 1:n
        k = i == j ? 0.0 :
            0.5 * Float64(kij[i, j]) + 0.5 * Float64(kij[j, i])
        sij = 0.5 * sigma[i] + 0.5 * sigma[j]
        eij = sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1.0 - k)
        pref = m[i] * m[j] * sij^3
        w1[i, j] = pref * eij
        w2[i, j] = pref * eij^2
    end
    all(isfinite, w1) && all(isfinite, w2) ||
        throw(ArgumentError("parameter combinations exceed the Float64 range"))
    return _Model(n, m, sigma, epsilon, w1, w2)
end

function _pure_model(model::_Model, i::Int)
    return _Model(1, [model.m[i]], [model.sigma[i]],
                  [model.epsilon[i]], fill(model.w1[i, i], 1, 1),
                  fill(model.w2[i, i], 1, 1))
end

function _horner(coefficients, eta)
    p = coefficients[end]
    for j in (length(coefficients) - 1):-1:1
        p = p * eta + coefficients[j]
    end
    return p
end

# The moment ratios below remove all 0/0 expressions in A.6 at zero density.
# This routine also accepts differentiation scalars and unnormalized
# independent composition variables for calculating chemical potentials.
function _terms(T, x, model::_Model)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
         for i in 1:model.n]
    c0 = 0.0
    c1 = 0.0
    c2 = 0.0
    c3 = 0.0
    for i in 1:model.n
        xm = x[i] * model.m[i]
        c0 = c0 + xm
        c1 = c1 + xm * d[i]
        c2 = c2 + xm * d[i]^2
        c3 = c3 + xm * d[i]^3
    end
    f1 = (c0 - 1.0) / c0
    f2 = f1 * (c0 - 2.0) / c0
    ac = [A0[j] + f1 * A1[j] + f2 * A2[j] for j in 1:7]
    bc = [B0[j] + f1 * B1[j] + f2 * B2[j] for j in 1:7]
    s1 = 0.0
    s2 = 0.0
    for i in 1:model.n, j in 1:model.n
        xx = x[i] * x[j]
        s1 = s1 + xx * model.w1[i, j]
        s2 = s2 + xx * model.w2[i, j]
    end
    return (
        T=T, x=x, d=d, m=model.m, mbar=c0, c3=c3,
        Q=3.0 * c1 * c2 / (c0 * c3),
        B=c2^3 / (c0 * c3^2),
        r2=c2 / c3,
        rho_A_per_eta=6.0 / (pi * c3),
        rho_mol_per_eta=6.0 / (pi * c3 * NUMBER_DENSITY_FACTOR),
        ac=ac, bc=bc, S1=s1 / T, S2=s2 / T^2
    )
end

# A.3-A.19. Contact values are evaluated as log1p(g-1), avoiding
# subtraction errors at very small density.
function _energy(eta, c)
    v = 1.0 - eta
    v2 = v^2
    v3 = v^3
    ahs = c.Q * eta / v + c.B * eta / v2 +
          (c.B - 1.0) * log1p(-eta)
    ahc = c.mbar * ahs
    for i in eachindex(c.x)
        q = 0.5 * c.d[i]
        gm1 = eta / v +
              3.0 * q * c.r2 * eta / v2 +
              2.0 * q^2 * c.r2^2 * eta^2 / v3
        ahc = ahc - c.x[i] * (c.m[i] - 1.0) * log1p(gm1)
    end
    f = (8.0 * eta - 2.0 * eta^2) / v^4
    g = (20.0 * eta - 27.0 * eta^2 +
         12.0 * eta^3 - 2.0 * eta^4) / (v2 * (2.0 - eta)^2)
    C1 = inv(1.0 + c.mbar * f + (1.0 - c.mbar) * g)
    I1 = _horner(c.ac, eta)
    I2 = _horner(c.bc, eta)
    rho_A = c.rho_A_per_eta * eta
    return ahc - 2.0 * pi * rho_A * I1 * c.S1 -
           pi * rho_A * c.mbar * C1 * I2 * c.S2
end

function _point(c, eta::Float64)
    a = _energy(_seed(eta, 1; logarithmic=true), c)
    rho = c.rho_mol_per_eta * eta
    Z = 1.0 + a.d[1]
    P = rho * R * c.T * Z
    slope = Z + a.dd
    g = Z > 0.0 ? a.v + Z - 1.0 - log(Z) : Inf
    ok = all(isfinite, (rho, Z, P, slope, a.v))
    return (eta=eta, rho=rho, Z=Z, P=P, a=a.v,
            slope=slope, g=g, ok=ok)
end

function _properties(model::_Model, T::Float64, rho::Float64, x)
    jt = _seed(T, 2)
    jr = _seed(rho, 1; logarithmic=true)
    jx = [_seed(x[i], i + 2) for i in 1:model.n]
    c = _terms(jt, jx, model)
    eta = (pi / 6.0) * jr * NUMBER_DENSITY_FACTOR * c.c3
    a = _energy(eta, c)
    Z = 1.0 + a.d[1]
    if !(Z > 0.0 && all(isfinite, (a.v, a.dd, Z)) &&
         all(isfinite, a.d))
        return nothing
    end
    sx = sum(x[i] * a.d[i + 2] for i in 1:model.n)
    lnphi = [a.v + Z - 1.0 + a.d[i + 2] - sx - log(Z)
             for i in 1:model.n]
    Ares = R * T * a.v
    Hres = R * T * (-T * a.d[2] + Z - 1.0)
    # The supplied entropy reference uses the same T and molar volume.
    # A.47 converts this to the same-T,P entropy by adding R*log(Z).
    Sres = R * (-T * a.d[2] - a.v)
    all(isfinite, lnphi) && all(isfinite, (Ares, Hres, Sres)) ||
        return nothing
    return (
        rho_mol_m3=rho, Z=Z, Ares_J_mol=Ares,
        Hres_J_mol=Hres, Sres_J_mol_K=Sres,
        lnphi=lnphi, converged=true
    )
end

function _golden_minimum(f, lo::Float64, hi::Float64)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = lo
    b = hi
    u = b - ratio * (b - a)
    v = a + ratio * (b - a)
    fu = f(u)
    fv = f(v)
    for iteration in 1:48
        if !isfinite(fu) || !isfinite(fv)
            return 0.5 * (a + b)
        end
        if fu < fv
            b = v
            v = u
            fv = fu
            u = b - ratio * (b - a)
            fu = f(u)
        else
            a = u
            u = v
            fu = fv
            v = a + ratio * (b - a)
            fv = f(v)
        end
    end
    return fu < fv ? u : v
end

function _slope_root(c, lo::Float64, hi::Float64)
    flo = _point(c, lo).slope
    for iteration in 1:80
        mid = 0.5 * (lo + hi)
        fm = _point(c, mid).slope
        isfinite(fm) || return nothing
        if fm == 0.0 || hi - lo <= 2.0e-13 * max(mid, 1.0e-8)
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

function _deduplicate(values::Vector{Float64}; rtol=1.0e-9)
    sort!(values)
    out = Float64[]
    for v in values
        if isempty(out) ||
           abs(v - out[end]) > rtol * max(abs(v), abs(out[end]), 1.0e-12)
            push!(out, v)
        end
    end
    return out
end

# Resolve spinodals before finding pressure roots. Optimizing sampled
# slope extrema also detects narrow negative-slope intervals near criticality.
function _spinodals(c)
    grid = Float64[0.0]
    append!(grid, exp.(range(log(1.0e-14), log(0.025); length=97)))
    append!(grid, collect(range(0.025, ETA_SEARCH_MAX; length=321)))
    sort!(grid)
    unique!(grid)
    slopes = [_point(c, eta).slope for eta in grid]
    nodes = [(grid[i], slopes[i]) for i in eachindex(grid)]
    for i in 2:(length(grid) - 1)
        a, b, d = slopes[i - 1], slopes[i], slopes[i + 1]
        all(isfinite, (a, b, d)) || continue
        ismin = b < a && b < d
        ismax = b > a && b > d
        if ismin || ismax
            f = ismin ? (eta -> _point(c, eta).slope) :
                        (eta -> -_point(c, eta).slope)
            eta = _golden_minimum(f, grid[i - 1], grid[i + 1])
            push!(nodes, (eta, _point(c, eta).slope))
        end
    end
    sort!(nodes; by=first)
    roots = Float64[]
    for i in 1:(length(nodes) - 1)
        lo, flo = nodes[i]
        hi, fhi = nodes[i + 1]
        hi > lo && all(isfinite, (flo, fhi)) || continue
        if flo == 0.0 && lo > 0.0
            push!(roots, lo)
        end
        if signbit(flo) != signbit(fhi)
            root = _slope_root(c, lo, hi)
            root === nothing || push!(roots, root)
        end
    end
    return _deduplicate(roots)
end

function _pressure_root(c, P::Float64, lo::Float64, hi::Float64)
    left = _point(c, lo)
    right = _point(c, hi)
    left.ok && right.ok || return nothing
    flo = left.P - P
    fhi = right.P - P
    tol = 2.0e-10 * P + 1.0e-300
    abs(flo) <= tol && return left
    abs(fhi) <= tol && return right
    signbit(flo) != signbit(fhi) || return nothing
    ideal = P / (R * c.T * c.rho_mol_per_eta)
    eta = lo < ideal < hi ? ideal : 0.5 * (lo + hi)
    for iteration in 1:180
        q = _point(c, eta)
        q.ok || return nothing
        f = q.P - P
        abs(f) <= tol && return q
        if signbit(f) == signbit(flo)
            lo = eta
            flo = f
        else
            hi = eta
            fhi = f
        end
        deriv = R * c.T * c.rho_mol_per_eta * q.slope
        proposed = deriv != 0.0 ? eta - f / deriv : NaN
        if !(isfinite(proposed) && lo < proposed < hi)
            proposed = 0.5 * (lo + hi)
        end
        if proposed == eta
            proposed = 0.5 * (lo + hi)
            proposed == eta && return nothing
        end
        eta = proposed
    end
    return nothing
end

function _density_roots(c, P::Float64, spins=nothing)
    spins === nothing && (spins = _spinodals(c))
    bounds = vcat(0.0, spins, ETA_SEARCH_MAX)
    roots = NamedTuple[]
    tol = 2.0e-10 * P + 1.0e-300
    for i in 1:(length(bounds) - 1)
        lo = bounds[i]
        hi = bounds[i + 1]
        left = _point(c, lo)
        right = _point(c, hi)
        left.ok && right.ok || continue
        min(left.P, right.P) - tol <= P <=
            max(left.P, right.P) + tol || continue
        q = _pressure_root(c, P, lo, hi)
        q === nothing && continue
        if q.rho > 0.0 && q.Z > 0.0 && q.slope >= -1.0e-10 &&
           isfinite(q.g)
            push!(roots, q)
        end
    end
    sort!(roots; by=q -> q.rho)
    out = NamedTuple[]
    for q in roots
        if isempty(out) ||
           abs(q.eta - out[end].eta) >
               1.0e-9 * max(q.eta, out[end].eta, 1.0e-12)
            push!(out, q)
        end
    end
    return out
end

function _lowest_gibbs(roots)
    best = roots[1]
    for q in roots
        q.g < best.g && (best = q)
    end
    return best
end

function _state_failure(n::Int, P::Float64, message::String)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, P_Pa=P,
        Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN,
        Sres_J_mol_K=NaN, lnphi=fill(NaN, n),
        converged=false, message=message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate nonassociating PC-SAFT at a specified molar density.
Temperature is in K, density in mol/m^3, sigma in angstrom, epsilon/k in K.
Zero density returns the exact ideal-gas limit. A mathematically valid
fixed-density state may have negative pressure or negative pressure slope.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive_scalar(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    composition = _composition(x, model.n)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    c = _terms(T, composition, model)
    eta = (pi / 6.0) * rho * NUMBER_DENSITY_FACTOR * c.c3
    isfinite(eta) && 0.0 <= eta < ETA_LIMIT ||
        throw(ArgumentError("density exceeds the physical packing-fraction domain"))
    q = _point(c, eta)
    if !q.ok
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
                converged=false, message="Nonfinite fixed-density evaluation")
    end
    return (P_Pa=q.P, Z=q.Z, Ares_J_mol=R * T * q.a,
            converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Return density, Z, residual A/H/S and log fugacity coefficients.
Phase is "stable", "vapor", or "liquid". Stable selects the minimum-Gibbs
homogeneous root; vapor/liquid select the lowest/highest stable density root.
Sres_J_mol_K refers to an ideal gas at the same temperature and molar
volume, matching the supplied public entropy reference. Add R*log(Z)
to obtain residual entropy relative to an ideal gas at the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive_scalar(T_K, "T_K")
    P = _positive_scalar(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    composition = _composition(x, model.n)
    masses = _masses(molar_mass_g_mol, model.n)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    branch = String(phase)
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _terms(T, composition, model)
    roots = _density_roots(c, P)
    isempty(roots) &&
        return _state_failure(model.n, P,
                              "No mechanically stable pressure root was resolved")
    q = branch == "vapor" ? roots[1] :
        branch == "liquid" ? roots[end] : _lowest_gibbs(roots)
    props = _properties(model, T, q.rho, composition)
    props === nothing &&
        return _state_failure(model.n, P,
                              "Nonfinite thermodynamic property evaluation")
    mass_density = q.rho * sum(composition .* masses) * 1.0e-3
    return merge(props, (P_Pa=P, rho_mass_kg_m3=mass_density, phase=branch))
end

function _sat_eval(c, spins, P::Float64)
    P > 0.0 && isfinite(P) || return nothing
    roots = _density_roots(c, P, spins)
    length(roots) >= 2 || return nothing
    vapor = roots[1]
    liquid = roots[end]
    liquid.rho > vapor.rho * (1.0 + 1.0e-6) || return nothing
    f = liquid.g - vapor.g
    isfinite(f) || return nothing
    return (f=f, liquid=liquid, vapor=vapor, P=P)
end

function _sat_result(q)
    return (
        P_Pa=q.P, rho_liquid_mol_m3=q.liquid.rho,
        rho_vapor_mol_m3=q.vapor.rho, converged=true
    )
end

function _saturation_interval(c, spins, pmin::Float64, pmax::Float64)
    pmax > 0.0 && pmax > pmin || return nothing
    span = pmax - max(pmin, 0.0)
    span > 0.0 || return nothing
    phi = pmax - 1.0e-6 * span
    high = _sat_eval(c, spins, phi)
    high === nothing && return nothing
    abs(high.f) <= 3.0e-11 && return _sat_result(high)
    if pmin > 0.0
        plo = pmin + 1.0e-6 * span
        plo < phi || return nothing
        low = _sat_eval(c, spins, plo)
        low === nothing && return nothing
    else
        plo = phi * exp(-12.0)
        low = nothing
        for iteration in 1:80
            plo > 0.0 || break
            trial = _sat_eval(c, spins, plo)
            if trial !== nothing &&
               (trial.f == 0.0 || signbit(trial.f) != signbit(high.f))
                low = trial
                break
            end
            plo *= exp(-8.0)
        end
        low === nothing && return nothing
    end
    abs(low.f) <= 3.0e-11 && return _sat_result(low)
    signbit(low.f) != signbit(high.f) || return nothing
    ulo = log(plo)
    uhi = log(phi)
    flo = low.f
    for iteration in 1:100
        u = 0.5 * (ulo + uhi)
        q = _sat_eval(c, spins, exp(u))
        q === nothing && return nothing
        if abs(q.f) <= 3.0e-11
            return _sat_result(q)
        end
        if signbit(q.f) == signbit(flo)
            ulo = u
            flo = q.f
        else
            uhi = u
        end
        if uhi - ulo <= 1.0e-11
            return abs(q.f) <= 1.0e-8 ? _sat_result(q) : nothing
        end
    end
    return nothing
end

function _saturation(model::_Model, T::Float64)
    c = _terms(T, [1.0], model)
    spins = _spinodals(c)
    length(spins) >= 2 || return nothing
    for i in 1:(length(spins) - 1)
        lo = spins[i]
        hi = spins[i + 1]
        _point(c, 0.5 * (lo + hi)).slope < 0.0 || continue
        pmax = _point(c, lo).P
        pmin = _point(c, hi).P
        q = _saturation_interval(c, spins, pmin, pmax)
        q === nothing || return q
    end
    return nothing
end

function _binary_composition(w::Float64)
    if w >= 0.0
        t = exp(-w)
        den = 1.0 + t
        y = [1.0 / den, t / den]
        ly = (-log1p(t), -w - log1p(t))
    else
        t = exp(w)
        den = 1.0 + t
        y = [t / den, 1.0 / den]
        ly = (w - log1p(t), -log1p(t))
    end
    return y, ly
end

function _logsum2(a::Float64, b::Float64)
    hi = max(a, b)
    return hi + log1p(exp(min(a, b) - hi))
end

function _bubble_eval(model::_Model, T::Float64, x, liquid_context,
                      liquid_spins, u::Float64, w::Float64)
    -650.0 <= u <= 650.0 && -690.0 <= w <= 690.0 || return nothing
    P = exp(u)
    y, ly = _binary_composition(w)
    liquid_roots = _density_roots(liquid_context, P, liquid_spins)
    isempty(liquid_roots) && return nothing
    vapor_context = _terms(T, y, model)
    vapor_roots = _density_roots(vapor_context, P)
    isempty(vapor_roots) && return nothing
    liquid = liquid_roots[end]
    vapor = vapor_roots[1]
    liquid.rho > vapor.rho * (1.0 + 1.0e-6) || return nothing
    lp = _properties(model, T, liquid.rho, x)
    vp = _properties(model, T, vapor.rho, y)
    lp === nothing && return nothing
    vp === nothing && return nothing
    f = (
        log(x[1]) + lp.lnphi[1] - ly[1] - vp.lnphi[1],
        log(x[2]) + lp.lnphi[2] - ly[2] - vp.lnphi[2]
    )
    all(isfinite, f) || return nothing
    merit = f[1]^2 + f[2]^2
    isfinite(merit) || return nothing
    stable = liquid.g <= _lowest_gibbs(liquid_roots).g + 1.0e-6 &&
             vapor.g <= _lowest_gibbs(vapor_roots).g + 1.0e-6
    return (
        f=f, merit=merit, stable=stable, P=P, y=y,
        liquid=liquid, vapor=vapor,
        lnphi_liquid=lp.lnphi, lnphi_vapor=vp.lnphi
    )
end

function _bubble_column(evaluate, u::Float64, w::Float64, base, column::Int)
    h = 2.0e-4
    for attempt in 1:6
        plus = column == 1 ? evaluate(u + h, w) : evaluate(u, w + h)
        minus = column == 1 ? evaluate(u - h, w) : evaluate(u, w - h)
        if plus !== nothing && minus !== nothing
            return ((plus.f[1] - minus.f[1]) / (2.0 * h),
                    (plus.f[2] - minus.f[2]) / (2.0 * h))
        elseif plus !== nothing
            return ((plus.f[1] - base.f[1]) / h,
                    (plus.f[2] - base.f[2]) / h)
        elseif minus !== nothing
            return ((base.f[1] - minus.f[1]) / h,
                    (base.f[2] - minus.f[2]) / h)
        end
        h *= 0.5
    end
    return nothing
end

function _bubble_solution(q)
    return (
        P_Pa=q.P, y_vapor=q.y,
        rho_liquid_mol_m3=q.liquid.rho,
        rho_vapor_mol_m3=q.vapor.rho,
        lnphi_liquid=q.lnphi_liquid, lnphi_vapor=q.lnphi_vapor,
        converged=true
    )
end

function _bubble_newton(evaluate, u::Float64, w::Float64)
    q = evaluate(u, w)
    q === nothing && return nothing
    for iteration in 1:70
        if max(abs(q.f[1]), abs(q.f[2])) <= 1.0e-8
            return q.stable ? _bubble_solution(q) : nothing
        end
        col1 = _bubble_column(evaluate, u, w, q, 1)
        col2 = _bubble_column(evaluate, u, w, q, 2)
        col1 === nothing && return nothing
        col2 === nothing && return nothing
        j11, j21 = col1
        j12, j22 = col2
        all(isfinite, (j11, j12, j21, j22)) || return nothing
        f1, f2 = q.f
        accepted = false
        for damping in (0.0, 1.0e-6, 1.0e-3, 1.0, 100.0)
            if damping == 0.0
                determinant = j11 * j22 - j12 * j21
                scale = max(j11^2, j12^2, j21^2, j22^2, 1.0e-300)
                abs(determinant) > 1.0e-12 * scale || continue
                du = (-f1 * j22 + j12 * f2) / determinant
                dw = (j21 * f1 - j11 * f2) / determinant
            else
                regularizer = damping *
                    max(j11^2 + j12^2 + j21^2 + j22^2, 1.0)
                a11 = j11^2 + j21^2 + regularizer
                a22 = j12^2 + j22^2 + regularizer
                a12 = j11 * j12 + j21 * j22
                b1 = -(j11 * f1 + j21 * f2)
                b2 = -(j12 * f1 + j22 * f2)
                determinant = a11 * a22 - a12^2
                determinant > 0.0 || continue
                du = (b1 * a22 - a12 * b2) / determinant
                dw = (a11 * b2 - a12 * b1) / determinant
            end
            all(isfinite, (du, dw)) || continue
            limiter = max(1.0, abs(du) / 2.0, abs(dw) / 4.0)
            du /= limiter
            dw /= limiter
            alpha = 1.0
            for attempt in 1:14
                unew = u + alpha * du
                wnew = w + alpha * dw
                trial = evaluate(unew, wnew)
                if trial !== nothing &&
                   (trial.merit < q.merit * (1.0 - 1.0e-4 * alpha) ||
                    max(abs(trial.f[1]), abs(trial.f[2])) <= 1.0e-8)
                    u = unew
                    w = wnew
                    q = trial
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

function _bubble_failure(n::Int, message::String)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message
    )
end

function _bubble_starts(model::_Model, T::Float64, x, liquid_context)
    pseudo = zeros(Float64, 2)
    for i in 1:2
        pure = _pure_model(model, i)
        sat = _saturation(pure, T)
        if sat !== nothing
            pseudo[i] = sat.P_Pa
        else
            c = _terms(T, [1.0], pure)
            q = _point(c, 0.03)
            scale = R * T * c.rho_mol_per_eta * 0.03
            pseudo[i] = 4.0 * (q.ok && q.P > 0.0 ? q.P : scale)
        end
        if !(isfinite(pseudo[i]) && pseudo[i] > 0.0)
            pseudo[i] = 1.0e5
        end
    end
    l1 = log(x[1]) + log(pseudo[1])
    l2 = log(x[2]) + log(pseudo[2])
    base_u = _logsum2(l1, l2)
    base_w = l1 - l2
    starts = Tuple{Float64,Float64}[]
    for factor in (1.0, 0.25, 4.0, 16.0)
        push!(starts, (base_u + log(factor), base_w))
    end
    for y1 in (0.02, 0.5, 0.98)
        push!(starts, (base_u, log(y1 / (1.0 - y1))))
    end
    # Additional parameter-derived liquid fugacity estimates.
    for eta in (0.35, 0.45, 0.55)
        q = _point(liquid_context, eta)
        q.ok && q.P > 0.0 && q.Z > 0.0 || continue
        props = _properties(model, T, q.rho, x)
        props === nothing && continue
        a = log(x[1]) + props.lnphi[1]
        b = log(x[2]) + props.lnphi[2]
        u = log(q.P) + _logsum2(a, b)
        w = a - b
        all(isfinite, (u, w)) && push!(starts, (u, w))
    end
    out = Tuple{Float64,Float64}[]
    for (u, w) in starts
        isfinite(u) && isfinite(w) && -650.0 <= u <= 650.0 || continue
        w = clamp(w, -690.0, 690.0)
        if !any(s -> abs(s[1] - u) < 1.0e-6 &&
                     abs(s[2] - w) < 1.0e-6, out)
            push!(out, (u, w))
        end
    end
    return out
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary vapor-liquid bubble point. Pure-fluid
inputs and binary compositions with one exactly zero mole fraction are
handled through the pure saturation calculation. Failure to resolve
distinct coexisting phases returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive_scalar(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    x = _composition(x_liquid, model.n)
    _masses(molar_mass_g_mol, model.n)
    active = findall(q -> q > 0.0, x)
    if length(active) == 1
        i = active[1]
        sat = _saturation(_pure_model(model, i), T)
        sat === nothing &&
            return _bubble_failure(model.n,
                                   "No distinct pure-fluid saturation phases were resolved")
        y = zeros(Float64, model.n)
        y[i] = 1.0
        return merge(sat, (y_vapor=y,))
    end
    liquid_context = _terms(T, x, model)
    liquid_spins = _spinodals(liquid_context)
    evaluate = (u, w) -> _bubble_eval(
        model, T, x, liquid_context, liquid_spins, u, w)
    starts = _bubble_starts(model, T, x, liquid_context)
    for (u, w) in starts
        answer = _bubble_newton(evaluate, u, w)
        answer === nothing || return answer
    end
    return _bubble_failure(model.n,
                          "Bubble iteration did not establish distinct equilibrium phases")
end

end