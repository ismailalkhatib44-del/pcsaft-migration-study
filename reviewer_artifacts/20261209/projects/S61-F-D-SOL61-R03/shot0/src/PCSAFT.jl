module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A, K_B

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_CLOSE = pi / (3.0 * sqrt(2.0))
const ETA_MAX = ETA_CLOSE - 1.0e-9

# Gross and Sadowski (2001), Table 1. Indices correspond to powers 0:6.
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

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

# A value, first derivatives, and a second derivative along seed direction 1.
# Direction 1 always represents molar density. Other directions are temperature
# and independent mole fractions. No external differentiation package is used.
struct _Jet{N}
    v::Float64
    g::NTuple{N,Float64}
    q::Float64
end

function _seed(v::Real, ::Val{N}, direction::Int) where {N}
    _Jet{N}(Float64(v), ntuple(i -> i == direction ? 1.0 : 0.0, N), 0.0)
end

Base.zero(a::_Jet{N}) where {N} =
    _Jet{N}(0.0, ntuple(i -> 0.0, N), 0.0)
Base.one(a::_Jet{N}) where {N} =
    _Jet{N}(1.0, ntuple(i -> 0.0, N), 0.0)

Base.:+(a::_Jet{N}, b::_Jet{N}) where {N} =
    _Jet{N}(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], N), a.q + b.q)
Base.:+(a::_Jet{N}, b::Real) where {N} =
    _Jet{N}(a.v + Float64(b), a.g, a.q)
Base.:+(a::Real, b::_Jet) = b + a
Base.:-(a::_Jet{N}) where {N} =
    _Jet{N}(-a.v, ntuple(i -> -a.g[i], N), -a.q)
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::_Jet) = a + (-b)

function Base.:*(a::_Jet{N}, b::_Jet{N}) where {N}
    _Jet{N}(a.v * b.v,
            ntuple(i -> a.g[i] * b.v + a.v * b.g[i], N),
            a.q * b.v + 2.0 * a.g[1] * b.g[1] + a.v * b.q)
end

Base.:*(a::_Jet{N}, b::Real) where {N} =
    _Jet{N}(a.v * Float64(b),
            ntuple(i -> a.g[i] * Float64(b), N), a.q * Float64(b))
Base.:*(a::Real, b::_Jet) = b * a

function Base.inv(a::_Jet{N}) where {N}
    iv = 1.0 / a.v
    _Jet{N}(iv, ntuple(i -> -a.g[i] * iv^2, N),
            2.0 * a.g[1]^2 * iv^3 - a.q * iv^2)
end

Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * (1.0 / Float64(b))
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet{N}, n::Integer) where {N}
    n == 0 && return one(a)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    f1 = n * a.v^(n - 1)
    f2 = n * (n - 1) * a.v^(n - 2)
    _Jet{N}(a.v^n, ntuple(i -> f1 * a.g[i], N),
            f1 * a.q + f2 * a.g[1]^2)
end

function Base.exp(a::_Jet{N}) where {N}
    v = exp(a.v)
    if v == 0.0 && a.v < -745.0
        return zero(a)
    end
    _Jet{N}(v, ntuple(i -> v * a.g[i], N),
            v * (a.q + a.g[1]^2))
end

function Base.log(a::_Jet{N}) where {N}
    iv = 1.0 / a.v
    _Jet{N}(log(a.v), ntuple(i -> a.g[i] * iv, N),
            a.q * iv - a.g[1]^2 * iv^2)
end

function Base.log1p(a::_Jet{N}) where {N}
    iv = 1.0 / (1.0 + a.v)
    _Jet{N}(log1p(a.v), ntuple(i -> a.g[i] * iv, N),
            a.q * iv - a.g[1]^2 * iv^2)
end

function _vector(values, name)
    (values isa AbstractVector || values isa Tuple) ||
        throw(ArgumentError("$name must be a vector or tuple"))
    result = try
        Float64.(collect(values))
    catch
        throw(ArgumentError("$name must contain real numeric values"))
    end
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite values"))
    result
end

function _composition(values)
    x = _vector(values, "composition")
    length(x) in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    all(v -> v >= 0.0, x) ||
        throw(ArgumentError("composition must be nonnegative"))
    total = sum(x)
    total > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one"))
    x ./ total
end

function _inputs(x, m, sigma, epsilon, kij)
    xv = _composition(x)
    n = length(xv)
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(ArgumentError("parameter vectors must match composition length"))
    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("segment energies must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    kv = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numeric values"))
    end
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <=
                1.0e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            average = 0.5 * kv[i, j] + 0.5 * kv[j, i]
            kv[i, j] = average
            kv[j, i] = average
        end
    end
    xv, _Model(mv, sv, ev, kv)
end

function _masses(values, n)
    masses = _vector(values, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar masses must match composition length"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    masses
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    v
end

function _nonnegative(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v >= 0.0 ||
        throw(ArgumentError("$name must be finite and nonnegative"))
    v
end

# Reduced residual Helmholtz energy Ares/(N k T).
# rho is mol/m3; diameters remain in angstrom.
# The mole fractions here are deliberately NOT renormalized: composition
# derivatives must hold the other mole fractions independent (Appendix A.33).
function _energy(T, rho, x, model::_Model)
    n = length(x)
    z = zero(T + rho + x[1])
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    q0, q1, q2, q3 = z, z, z, z
    for i in 1:n
        w = x[i] * model.m[i]
        q0 = q0 + w
        q1 = q1 + w * d[i]
        q2 = q2 + w * d[i]^2
        q3 = q3 + w * d[i]^3
    end
    number_density = rho * NUMBER_DENSITY_FACTOR
    eta = (pi / 6.0) * number_density * q3
    zeta2 = (pi / 6.0) * number_density * q2
    u = 1.0 - eta

    # Algebraically identical to A.6, without divisions by density or eta.
    # This form is defined, and differentiable, at rho = 0.
    ratio_a = (q1 * q2) / (q0 * q3)
    ratio_b = q2^3 / (q0 * q3^2)
    ahs = 3.0 * ratio_a * eta / u +
          ratio_b * eta / u^2 +
          (ratio_b - 1.0) * log1p(-eta)
    ahc = q0 * ahs
    for i in 1:n
        # g_ii - 1, evaluated without subtracting nearly equal numbers.
        gm1 = eta / u + 1.5 * d[i] * zeta2 / u^2 +
              0.5 * d[i]^2 * zeta2^2 / u^3
        ahc = ahc - x[i] * (model.m[i] - 1.0) * log1p(gm1)
    end

    w1 = (q0 - 1.0) / q0
    w2 = w1 * (q0 - 2.0) / q0
    i1 = A0[7] + w1 * A1[7] + w2 * A2[7]
    i2 = B0[7] + w1 * B1[7] + w2 * B2[7]
    for j in 6:-1:1
        i1 = i1 * eta + A0[j] + w1 * A1[j] + w2 * A2[j]
        i2 = i2 * eta + B0[j] + w1 * B1[j] + w2 * B2[j]
    end

    h1 = (8.0 * eta - 2.0 * eta^2) / u^4
    h2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
          2.0 * eta^4) / (u^2 * (2.0 - eta)^2)
    c1 = inv(1.0 + q0 * h1 + (1.0 - q0) * h2)

    s1, s2 = z, z
    for i in 1:n, j in 1:n
        sigma_ij = 0.5 * (model.sigma[i] + model.sigma[j])
        epsilon_ij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
                     (1.0 - model.kij[i, j])
        tau = epsilon_ij / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * sigma_ij^3
        s1 = s1 + w * tau
        s2 = s2 + w * tau^2
    end
    adisp = -2.0 * pi * number_density * i1 * s1 -
            pi * number_density * q0 * c1 * i2 * s2
    ahc + adisp
end

function _volume_factor(T, x, model)
    q3 = 0.0
    for i in eachindex(x)
        d = model.sigma[i] *
            (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        q3 += x[i] * model.m[i] * d^3
    end
    (pi / 6.0) * NUMBER_DENSITY_FACTOR * q3
end

function _curve_density(T, rho, x, model)
    a = _energy(T, _seed(rho, Val(1), 1), x, model)
    Z = 1.0 + rho * a.g[1]
    P = R * T * rho * Z
    slope = R * T * (1.0 + 2.0 * rho * a.g[1] + rho^2 * a.q)
    (rho=rho, P=P, Z=Z, a=a.v, slope=slope)
end

function _curve_eta(T, eta, x, model, factor)
    c = _curve_density(T, eta / factor, x, model)
    (eta=eta, rho=c.rho, P=c.P, Z=c.Z, a=c.a, slope=c.slope)
end

function _properties(T, rho, x, model)
    n = length(x)
    directions = Val(n + 2)
    rj = _seed(rho, directions, 1)
    tj = _seed(T, directions, 2)
    xj = [_seed(x[i], directions, i + 2) for i in 1:n]
    a = _energy(tj, rj, xj, model)
    Z = 1.0 + rho * a.g[1]
    if !(isfinite(a.v) && all(isfinite, a.g) && isfinite(a.q) &&
         isfinite(Z) && Z > 0.0)
        return nothing
    end
    logZ = log(Z)
    weighted = sum(x[i] * a.g[i + 2] for i in 1:n)
    lnphi = [a.v + Z - 1.0 + a.g[i + 2] - weighted - logZ
             for i in 1:n]
    all(isfinite, lnphi) || return nothing
    A = R * T * a.v
    H = R * T * (-T * a.g[2] + Z - 1.0)
    S = -R * (a.v + T * a.g[2])
    SPT = S + R * logZ
    G = R * T * (a.v + Z - 1.0 - logZ)
    P = R * T * rho * Z
    slope = R * T * (1.0 + 2.0 * rho * a.g[1] + rho^2 * a.q)
    all(isfinite, (A, H, S, SPT, G, P, slope)) || return nothing
    (rho=rho, P=P, Z=Z, a=a.v, aT=a.g[2], A=A, H=H, S=S,
     SPT=SPT, G=G, lnphi=lnphi, slope=slope)
end

_opposite(a, b) = (a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0)

struct _Isotherm
    factor::Float64
    nodes::Vector{Float64}
    pressures::Vector{Float64}
    slopes::Vector{Float64}
    spins::Vector{Float64}
end

function _minimum_slope(T, left, right, x, model, factor)
    golden = (sqrt(5.0) - 1.0) / 2.0
    a, b = left, right
    c = b - golden * (b - a)
    d = a + golden * (b - a)
    fc = _curve_eta(T, c, x, model, factor).slope
    fd = _curve_eta(T, d, x, model, factor).slope
    for iteration in 1:52
        if fc < fd
            b, d, fd = d, c, fc
            c = b - golden * (b - a)
            fc = _curve_eta(T, c, x, model, factor).slope
        else
            a, c, fc = c, d, fd
            d = a + golden * (b - a)
            fd = _curve_eta(T, d, x, model, factor).slope
        end
    end
    fc < fd ? c : d
end

function _slope_zero(T, left, right, x, model, factor)
    a, b = left, right
    fa = _curve_eta(T, a, x, model, factor).slope
    for iteration in 1:70
        mid = a + 0.5 * (b - a)
        (mid == a || mid == b) && return mid
        fm = _curve_eta(T, mid, x, model, factor).slope
        fm == 0.0 && return mid
        if _opposite(fa, fm)
            b = mid
        else
            a, fa = mid, fm
        end
    end
    a + 0.5 * (b - a)
end

function _build_isotherm(T, x, model)
    factor = _volume_factor(T, x, model)
    isfinite(factor) && factor > 0.0 || return nothing
    logs = 10.0 .^ collect(range(-14.0, log10(0.08); length=100))
    linear = collect(range(0.08, ETA_MAX; length=361))
    nodes = sort!(unique!(vcat([0.0], logs, linear)))
    pressures = Float64[]
    slopes = Float64[]
    for eta in nodes
        c = _curve_eta(T, eta, x, model, factor)
        isfinite(c.P) && isfinite(c.slope) || return nothing
        push!(pressures, c.P)
        push!(slopes, c.slope)
    end

    # A narrow pair of spinodals may lie between positive sampled slopes.
    # Refine sampled local minima to detect this near-critical situation.
    extra = Float64[]
    for i in 2:(length(nodes) - 1)
        if slopes[i] > 0.0 && slopes[i] <= slopes[i - 1] &&
           slopes[i] < slopes[i + 1]
            eta = _minimum_slope(T, nodes[i - 1], nodes[i + 1],
                                 x, model, factor)
            c = _curve_eta(T, eta, x, model, factor)
            isfinite(c.P) && isfinite(c.slope) || return nothing
            c.slope < 0.0 && push!(extra, eta)
        end
    end
    for eta in extra
        c = _curve_eta(T, eta, x, model, factor)
        push!(nodes, eta)
        push!(pressures, c.P)
        push!(slopes, c.slope)
    end
    order = sortperm(nodes)
    nodes, pressures, slopes = nodes[order], pressures[order], slopes[order]

    spins = Float64[]
    for i in 1:(length(nodes) - 1)
        slopes[i] == 0.0 && push!(spins, nodes[i])
        if _opposite(slopes[i], slopes[i + 1])
            push!(spins, _slope_zero(T, nodes[i], nodes[i + 1],
                                     x, model, factor))
        end
    end
    spins = sort!(unique!(spins))
    for eta in spins
        if !(eta in nodes)
            c = _curve_eta(T, eta, x, model, factor)
            isfinite(c.P) && isfinite(c.slope) || return nothing
            push!(nodes, eta)
            push!(pressures, c.P)
            push!(slopes, c.slope)
        end
    end
    order = sortperm(nodes)
    _Isotherm(factor, nodes[order], pressures[order], slopes[order], spins)
end

function _refine_pressure(T, P, left, right, x, model, factor)
    a, b = left, right
    ca = _curve_eta(T, a, x, model, factor)
    cb = _curve_eta(T, b, x, model, factor)
    fa, fb = ca.P - P, cb.P - P
    tolerance = 5.0e-10 * P
    abs(fa) <= tolerance && return ca
    abs(fb) <= tolerance && return cb
    _opposite(fa, fb) || return nothing
    ideal_eta = P * factor / (R * T)
    eta = a < ideal_eta < b ? ideal_eta : a + 0.5 * (b - a)
    best = abs(fa) < abs(fb) ? ca : cb
    best_error = min(abs(fa), abs(fb))

    for iteration in 1:120
        c = _curve_eta(T, eta, x, model, factor)
        isfinite(c.P) && isfinite(c.slope) || return nothing
        f = c.P - P
        if abs(f) < best_error
            best, best_error = c, abs(f)
        end
        abs(f) <= tolerance && return c
        if _opposite(fa, f)
            b, fb = eta, f
        else
            a, fa = eta, f
        end
        next_eta = c.slope == 0.0 ? NaN : eta - f * factor / c.slope
        if !(isfinite(next_eta) && a < next_eta < b) || next_eta == eta
            next_eta = a + 0.5 * (b - a)
        end
        (next_eta == a || next_eta == b) && break
        eta = next_eta
    end
    best_error <= 2.0e-8 * P ? best : nothing
end

function _density_roots(T, P, x, model, isotherm=nothing)
    iso = isotherm === nothing ? _build_isotherm(T, x, model) : isotherm
    iso === nothing && return NamedTuple[]
    candidates = NamedTuple[]
    tolerance = 5.0e-10 * P
    for i in 1:(length(iso.nodes) - 1)
        f1 = iso.pressures[i] - P
        f2 = iso.pressures[i + 1] - P
        if abs(f1) <= tolerance
            push!(candidates, _curve_eta(T, iso.nodes[i], x, model, iso.factor))
        end
        if _opposite(f1, f2)
            c = _refine_pressure(T, P, iso.nodes[i], iso.nodes[i + 1],
                                 x, model, iso.factor)
            c === nothing || push!(candidates, c)
        end
    end
    if abs(iso.pressures[end] - P) <= tolerance
        push!(candidates, _curve_eta(T, iso.nodes[end], x, model, iso.factor))
    end
    filter!(c -> isfinite(c.rho) && c.rho > 0.0 && c.Z > 0.0 &&
                 c.slope > 0.0 && abs(c.P - P) <= 2.0e-8 * P, candidates)
    sort!(candidates; by=c -> c.rho)
    roots = NamedTuple[]
    for c in candidates
        if isempty(roots) ||
           abs(c.rho - roots[end].rho) >
               1.0e-8 * max(c.rho, roots[end].rho, 1.0e-100)
            push!(roots, c)
        end
    end
    roots
end

function _state_failure(n, message)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
     Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
     Gres_J_mol=NaN, lnphi=fill(NaN, n), P_Pa=NaN,
     converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at an explicit molar density. Returns pressure in Pa,
total compressibility factor Z, residual Helmholtz energy in J/mol, and a
convergence flag. Zero density is allowed. Negative calculated pressure or a
negative pressure derivative can occur on a homogeneous unstable branch.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _nonnegative(rho_mol_m3, "molar density")
    xv, model = _inputs(x, m, sigma_A, epsilon_K, kij)
    eta = rho * _volume_factor(T, xv, model)
    isfinite(eta) && eta < ETA_CLOSE ||
        throw(DomainError(eta, "packing fraction must be below closest packing"))
    c = _curve_density(T, rho, xv, model)
    A = R * T * c.a
    good = all(isfinite, (c.P, c.Z, A, c.slope))
    if !good
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false,
                mechanically_stable=false,
                message="Nonfinite fixed-density calculation")
    end
    (P_Pa=c.P, Z=c.Z, Ares_J_mol=A, converged=true,
     mechanically_stable=c.slope > 0.0,
     dP_drho=c.slope, message="converged")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous root. `phase` is "stable", "vapor",
or "liquid". Stable minimizes molar Gibbs energy among homogeneous roots;
vapor/liquid select the lowest/highest density root. Sres_J_mol_K uses the
fixed-volume ideal-gas reference of the supplied public table.
Sres_PT_J_mol_K additionally includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xv, model = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xv))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    selection = lowercase(String(phase))
    selection in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    roots = _density_roots(T, P, xv, model)
    isempty(roots) &&
        return _state_failure(length(xv), "No converged mechanically stable density root")
    index = if selection == "vapor"
        1
    elseif selection == "liquid"
        length(roots)
    else
        argmin([c.a + c.Z - 1.0 - log(c.Z) for c in roots])
    end
    p = _properties(T, roots[index].rho, xv, model)
    p === nothing &&
        return _state_failure(length(xv), "Nonfinite thermodynamic derivatives")
    mass_density = p.rho * sum(xv .* masses) * 1.0e-3
    (rho_mol_m3=p.rho, rho_mass_kg_m3=mass_density, Z=p.Z,
     Ares_J_mol=p.A, Hres_J_mol=p.H, Sres_J_mol_K=p.S,
     Sres_PT_J_mol_K=p.SPT, Gres_J_mol=p.G, lnphi=p.lnphi,
     P_Pa=p.P, converged=true, message="converged")
end

function _sat_trial(T, P, x, model, iso)
    roots = _density_roots(T, P, x, model, iso)
    length(roots) >= 2 || return nothing
    roots[end].rho > roots[1].rho * (1.0 + 2.0e-6) || return nothing
    liquid = _properties(T, roots[end].rho, x, model)
    vapor = _properties(T, roots[1].rho, x, model)
    (liquid === nothing || vapor === nothing) && return nothing
    f = sum(x .* (liquid.lnphi .- vapor.lnphi))
    isfinite(f) || return nothing
    (P=P, liquid=liquid, vapor=vapor, f=f)
end

# Used only for one active component, including binary composition endpoints.
function _saturation(T, x, model, iso)
    iso === nothing && return nothing
    length(iso.spins) >= 2 || return nothing
    upper = _curve_eta(T, iso.spins[1], x, model, iso.factor).P
    lower = max(0.0, _curve_eta(T, iso.spins[end], x, model, iso.factor).P)
    isfinite(upper) && upper > lower && upper > 0.0 || return nothing
    span = upper - lower
    high = upper - 1.0e-7 * span
    low = lower > 0.0 ? lower + 1.0e-7 * span : 0.0
    probe = low > 0.0 ? 0.5 * (low + high) : high * 1.0e-8
    probe_roots = _density_roots(T, probe, x, model, iso)
    estimate = log(high) - 15.0
    if !isempty(probe_roots)
        l = probe_roots[end]
        estimate = log(l.rho) + log(R * T) + l.a + l.Z - 1.0
    end
    lo = low > 0.0 ? log(low) :
         max(-690.0, min(log(high) - 30.0, estimate - 8.0))
    hi = log(high)
    isfinite(lo) && isfinite(hi) && lo < hi || return nothing
    grid = collect(range(lo, hi; length=72))
    isfinite(estimate) && lo < estimate < hi && push!(grid, estimate)
    sort!(grid)
    previous = nothing
    for u in grid
        trial = _sat_trial(T, exp(u), x, model, iso)
        trial === nothing && continue
        abs(trial.f) <= 2.0e-8 && return trial
        if previous !== nothing && _opposite(previous.f, trial.f)
            a, b = log(previous.P), log(trial.P)
            fa = previous.f
            best = abs(previous.f) < abs(trial.f) ? previous : trial
            for iteration in 1:90
                mid = a + 0.5 * (b - a)
                candidate = _sat_trial(T, exp(mid), x, model, iso)
                candidate === nothing && return nothing
                abs(candidate.f) < abs(best.f) && (best = candidate)
                abs(candidate.f) <= 2.0e-8 && return candidate
                if _opposite(fa, candidate.f)
                    b = mid
                else
                    a, fa = mid, candidate.f
                end
                (a == b || abs(b - a) < 1.0e-13) && break
            end
            return abs(best.f) <= 2.0e-7 ? best : nothing
        end
        previous = trial
    end
    nothing
end

function _binary_y(v)
    if v >= 0.0
        l1 = -log1p(exp(-v))
        l2 = l1 - v
    else
        l2 = -log1p(exp(v))
        l1 = l2 + v
    end
    y = [exp(l1), exp(l2)]
    y ./= sum(y)
    y, (l1, l2)
end

function _logsum2(a, b)
    h = max(a, b)
    h + log1p(exp(min(a, b) - h))
end

function _initial_logit(y)
    log(max(y[1], 1.0e-300)) - log(max(y[2], 1.0e-300))
end

function _bubble_eval(T, u, v, x, model, liquid_iso)
    isfinite(u) && isfinite(v) && abs(u) <= 700.0 && abs(v) <= 700.0 ||
        return nothing
    P = exp(u)
    y, logy = _binary_y(v)
    lr = _density_roots(T, P, x, model, liquid_iso)
    isempty(lr) && return nothing
    vr = _density_roots(T, P, y, model)
    isempty(vr) && return nothing
    lr[end].rho > vr[1].rho * (1.0 + 2.0e-6) || return nothing
    liquid = _properties(T, lr[end].rho, x, model)
    vapor = _properties(T, vr[1].rho, y, model)
    (liquid === nothing || vapor === nothing) && return nothing
    residual = ntuple(i -> log(x[i]) + liquid.lnphi[i] -
                           logy[i] - vapor.lnphi[i], 2)
    all(isfinite, residual) || return nothing
    (P=P, y=y, residual=residual, liquid=liquid, vapor=vapor, v=v)
end

_residual_norm(c) = max(abs(c.residual[1]), abs(c.residual[2]))

function _bubble_column(T, u, v, x, model, iso, base, direction)
    h = 2.0e-4
    plus = direction == 1 ?
        _bubble_eval(T, u + h, v, x, model, iso) :
        _bubble_eval(T, u, v + h, x, model, iso)
    minus = direction == 1 ?
        _bubble_eval(T, u - h, v, x, model, iso) :
        _bubble_eval(T, u, v - h, x, model, iso)
    if plus !== nothing && minus !== nothing
        return ntuple(i -> (plus.residual[i] - minus.residual[i]) / (2.0 * h), 2)
    elseif plus !== nothing
        return ntuple(i -> (plus.residual[i] - base.residual[i]) / h, 2)
    elseif minus !== nothing
        return ntuple(i -> (base.residual[i] - minus.residual[i]) / h, 2)
    end
    nothing
end

function _bubble_newton(T, P0, y0, x, model, iso)
    isfinite(P0) && P0 > 0.0 || return nothing
    u = log(P0)
    v = clamp(_initial_logit(y0), -690.0, 690.0)
    base = _bubble_eval(T, u, v, x, model, iso)
    base === nothing && return nothing
    for iteration in 1:55
        err = _residual_norm(base)
        err <= 2.0e-8 && return base
        c1 = _bubble_column(T, u, v, x, model, iso, base, 1)
        c2 = _bubble_column(T, u, v, x, model, iso, base, 2)
        (c1 === nothing || c2 === nothing) && return nothing
        determinant = c1[1] * c2[2] - c2[1] * c1[2]
        isfinite(determinant) && abs(determinant) > 1.0e-12 || return nothing
        r1, r2 = base.residual
        du = (-r1 * c2[2] + c2[1] * r2) / determinant
        dv = (c1[2] * r1 - c1[1] * r2) / determinant
        all(isfinite, (du, dv)) || return nothing
        scale = max(1.0, abs(du) / 2.0, abs(dv) / 4.0)
        du, dv = du / scale, dv / scale
        accepted = false
        for backtrack in 0:14
            alpha = 0.5^backtrack
            unew, vnew = u + alpha * du, v + alpha * dv
            candidate = _bubble_eval(T, unew, vnew, x, model, iso)
            if candidate !== nothing &&
               _residual_norm(candidate) < err * (1.0 - 1.0e-4 * alpha)
                u, v, base = unew, vnew, candidate
                accepted = true
                break
            end
        end
        accepted || return nothing
    end
    _residual_norm(base) <= 2.0e-7 ? base : nothing
end

# Successive substitution provides a pressure residual for a bracketed fallback.
function _bubble_ss(T, P, y0, x, model, iso)
    lr = _density_roots(T, P, x, model, iso)
    isempty(lr) && return nothing
    liquid = _properties(T, lr[end].rho, x, model)
    liquid === nothing && return nothing
    v = clamp(_initial_logit(y0), -690.0, 690.0)
    old_error = Inf
    for iteration in 1:65
        y, logy = _binary_y(v)
        vr = _density_roots(T, P, y, model)
        isempty(vr) && return nothing
        vapor = _properties(T, vr[1].rho, y, model)
        vapor === nothing && return nothing
        lw1 = log(x[1]) + liquid.lnphi[1] - vapor.lnphi[1]
        lw2 = log(x[2]) + liquid.lnphi[2] - vapor.lnphi[2]
        all(isfinite, (lw1, lw2)) || return nothing
        target = lw1 - lw2
        err = abs(target - v)
        if err <= 2.0e-8
            liquid.rho > vapor.rho * (1.0 + 2.0e-6) || return nothing
            residual = (lw1 - logy[1], lw2 - logy[2])
            return (P=P, y=y, residual=residual, liquid=liquid,
                    vapor=vapor, v=v, f=_logsum2(lw1, lw2))
        end
        damping = err > old_error ? 0.3 : 0.65
        v = clamp(v + damping * (target - v), -690.0, 690.0)
        old_error = err
    end
    nothing
end

function _bubble_bracket(T, left, right, x, model, iso)
    a, b = log(left.P), log(right.P)
    fa = left.f
    best = abs(left.f) < abs(right.f) ? left : right
    for iteration in 1:70
        mid = a + 0.5 * (b - a)
        yseed, unused = _binary_y(0.5 * (left.v + right.v))
        trial = _bubble_ss(T, exp(mid), yseed, x, model, iso)
        trial === nothing &&
            (trial = _bubble_ss(T, exp(mid), best.y, x, model, iso))
        trial === nothing && return nothing
        abs(trial.f) < abs(best.f) && (best = trial)
        if abs(trial.f) <= 2.0e-8
            refined = _bubble_newton(T, trial.P, trial.y, x, model, iso)
            refined !== nothing && return refined
            return _residual_norm(trial) <= 2.0e-7 ? trial : nothing
        end
        if _opposite(fa, trial.f)
            b, right = mid, trial
        else
            a, fa, left = mid, trial.f, trial
        end
        abs(b - a) < 1.0e-12 && break
    end
    _residual_norm(best) <= 2.0e-7 ? best : nothing
end

function _bubble_failure(n, message)
    (P_Pa=NaN, y_vapor=fill(NaN, n), rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN, converged=false, message=message)
end

function _bubble_result(P, y, liquid, vapor, x)
    error = maximum(abs(log(x[i]) + liquid.lnphi[i] -
                        log(y[i]) - vapor.lnphi[i])
                    for i in eachindex(x) if x[i] > 0.0)
    good = isfinite(error) && error <= 2.0e-7 &&
           liquid.rho > vapor.rho * (1.0 + 2.0e-6) &&
           liquid.slope > 0.0 && vapor.slope > 0.0 &&
           abs(liquid.P - P) <= 3.0e-8 * P &&
           abs(vapor.P - P) <= 3.0e-8 * P
    good || return _bubble_failure(length(x), "Coexistence verification failed")
    ynormalized = y ./ sum(y)
    (P_Pa=P, y_vapor=ynormalized, rho_liquid_mol_m3=liquid.rho,
     rho_vapor_mol_m3=vapor.rho, lnphi_liquid=liquid.lnphi,
     lnphi_vapor=vapor.lnphi, fugacity_log_error=error,
     converged=true, message="converged")
end

function _unique_log_seeds(values)
    result = Float64[]
    for v in values
        if isfinite(v) && -690.0 <= v <= 690.0 &&
           all(w -> abs(v - w) > 1.0e-6, result)
            push!(result, v)
        end
    end
    result
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from component fugacity equality. Returns Pa,
normalized vapor composition, and molar densities of the two phases.
One-component input and binary endpoints use the pure saturation solver.
Failures return converged=false with NaN numerical outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, model = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    iso = _build_isotherm(T, x, model)
    iso === nothing &&
        return _bubble_failure(length(x), "Nonfinite liquid isotherm")

    active = findall(v -> v > 0.0, x)
    if length(active) == 1
        sat = _saturation(T, x, model, iso)
        sat === nothing &&
            return _bubble_failure(length(x), "No converged pure-fluid coexistence")
        return _bubble_result(sat.P, copy(x), sat.liquid, sat.vapor, x)
    end

    log_estimates = Float64[]
    for i in 1:2
        pure = _Model([model.m[i]], [model.sigma[i]],
                      [model.epsilon[i]], zeros(1, 1))
        pure_x = [1.0]
        pure_iso = _build_isotherm(T, pure_x, pure)
        sat = _saturation(T, pure_x, pure, pure_iso)
        if sat !== nothing
            push!(log_estimates, log(sat.P))
        else
            factor = _volume_factor(T, pure_x, pure)
            logscale = log(R * T) - log(factor)
            approximate = logscale +
                          clamp(3.0 - 3.5 * model.m[i] * model.epsilon[i] / T,
                                -60.0, 8.0)
            push!(log_estimates, approximate)
        end
    end
    lw1 = log(x[1]) + log_estimates[1]
    lw2 = log(x[2]) + log_estimates[2]
    initial_logP = _logsum2(lw1, lw2)
    yguess, unused = _binary_y(clamp(lw1 - lw2, -690.0, 690.0))
    if isfinite(initial_logP) && abs(initial_logP) <= 690.0
        trial = _bubble_newton(T, exp(initial_logP), yguess, x, model, iso)
        trial !== nothing &&
            return _bubble_result(trial.P, trial.y, trial.liquid, trial.vapor, x)
    end

    logscale = log(R * T) - log(iso.factor)
    seeds = [initial_logP,
             initial_logP - 2.0, initial_logP + 2.0,
             initial_logP - 5.0, initial_logP + 5.0,
             logscale - 12.0, logscale - 8.0, logscale - 5.0,
             logscale - 3.0, logscale - 1.0]
    for eta in iso.spins
        Pspin = _curve_eta(T, eta, x, model, iso.factor).P
        if Pspin > 0.0 && isfinite(Pspin)
            push!(seeds, log(Pspin) - 0.5)
            push!(seeds, log(Pspin) + 0.5)
        end
    end
    seeds = _unique_log_seeds(seeds)
    yseeds = [yguess, copy(x), [0.99, 0.01], [0.5, 0.5], [0.01, 0.99]]
    for u in seeds, yseed in yseeds
        trial = _bubble_newton(T, exp(u), yseed, x, model, iso)
        if trial !== nothing
            return _bubble_result(trial.P, trial.y,
                                  trial.liquid, trial.vapor, x)
        end
    end

    # Bracket the pressure residual after converging the vapor composition.
    grid = vcat(seeds,
                collect(range(initial_logP - 12.0, initial_logP + 6.0; length=28)),
                collect(range(logscale - 24.0, logscale + 1.0; length=30)))
    grid = sort!(_unique_log_seeds(grid))
    previous = nothing
    continuation = yguess
    for u in grid
        trial = _bubble_ss(T, exp(u), continuation, x, model, iso)
        trial === nothing &&
            (trial = _bubble_ss(T, exp(u), yguess, x, model, iso))
        trial === nothing && continue
        continuation = trial.y
        if _residual_norm(trial) <= 2.0e-7
            return _bubble_result(trial.P, trial.y,
                                  trial.liquid, trial.vapor, x)
        end
        if previous !== nothing && _opposite(previous.f, trial.f)
            root = _bubble_bracket(T, previous, trial, x, model, iso)
            root !== nothing &&
                return _bubble_result(root.P, root.y,
                                      root.liquid, root.vapor, x)
        end
        previous = trial
    end
    _bubble_failure(length(x), "No converged distinct liquid-vapor bubble point")
end

end