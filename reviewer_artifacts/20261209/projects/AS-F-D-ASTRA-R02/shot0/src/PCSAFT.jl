module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_AV = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_AV * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_SEARCH_MAX = ETA_MAX * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Entries correspond to powers 0:6.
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

# Four independent derivatives: T, molar density, x_1, x_2.
# Composition is deliberately unconstrained inside the derivative kernel.
struct D4
    v::Float64
    g::NTuple{4,Float64}
end

D4(v::Real) = D4(Float64(v), (0.0, 0.0, 0.0, 0.0))
_seed(v::Real, k::Int) =
    D4(Float64(v), ntuple(i -> i == k ? 1.0 : 0.0, 4))

Base.zero(::D4) = D4(0.0)
Base.zero(::Type{D4}) = D4(0.0)
Base.one(::D4) = D4(1.0)
Base.one(::Type{D4}) = D4(1.0)

Base.:+(a::D4, b::D4) =
    D4(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], 4))
Base.:+(a::D4, b::Real) = D4(a.v + b, a.g)
Base.:+(a::Real, b::D4) = b + a
Base.:-(a::D4) = D4(-a.v, ntuple(i -> -a.g[i], 4))
Base.:-(a::D4, b::D4) = a + (-b)
Base.:-(a::D4, b::Real) = a + (-b)
Base.:-(a::Real, b::D4) = D4(a) - b

Base.:*(a::D4, b::D4) =
    D4(a.v * b.v, ntuple(i -> a.g[i] * b.v + a.v * b.g[i], 4))
Base.:*(a::D4, b::Real) =
    D4(a.v * b, ntuple(i -> a.g[i] * b, 4))
Base.:*(a::Real, b::D4) = b * a

function Base.:/(a::D4, b::D4)
    z = a.v / b.v
    return D4(z, ntuple(i -> (a.g[i] - z * b.g[i]) / b.v, 4))
end
Base.:/(a::D4, b::Real) =
    D4(a.v / b, ntuple(i -> a.g[i] / b, 4))
Base.:/(a::Real, b::D4) = D4(a) / b
Base.inv(a::D4) = 1.0 / a

function Base.:^(a::D4, n::Integer)
    n == 0 && return D4(1.0)
    n < 0 && return inv(a^(-n))
    z = a.v^n
    c = n * a.v^(n - 1)
    return D4(z, ntuple(i -> c * a.g[i], 4))
end

function Base.exp(a::D4)
    z = exp(a.v)
    return D4(z, ntuple(i -> z * a.g[i], 4))
end
Base.log(a::D4) =
    D4(log(a.v), ntuple(i -> a.g[i] / a.v, 4))
Base.log1p(a::D4) =
    D4(log1p(a.v), ntuple(i -> a.g[i] / (1.0 + a.v), 4))

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    z = Float64(v)
    isfinite(z) && z > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$name must contain real values"))
    w = Float64.(collect(v))
    all(isfinite, w) ||
        throw(ArgumentError("$name must contain finite values"))
    return w
end

function _prepare(T, x, m, sigma, epsilon, kij)
    t = _positive(T, "temperature")
    xx = _vector(x, "composition")
    mm = _vector(m, "segment numbers")
    ss = _vector(sigma, "segment diameters")
    ee = _vector(epsilon, "energy parameters")
    n = length(xx)
    (n == 1 || n == 2) ||
        throw(ArgumentError("only one or two components are supported"))
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("parameter vectors must match composition length"))
    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(z -> z > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(z -> z > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(z -> z > 0.0, ee) ||
        throw(ArgumentError("energy parameters must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij dimensions must match composition"))
    all(z -> z isa Real, kij) ||
        throw(ArgumentError("kij must be real"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            tol = 1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i]))
            abs(kk[i, j] - kk[j, i]) <= tol ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    return t, xx, Model(mm, ss, ee, kk)
end

function _masses(mass, n)
    mass = _vector(mass, "molar masses")
    length(mass) == n ||
        throw(ArgumentError("molar masses must match composition length"))
    all(z -> z > 0.0, mass) ||
        throw(ArgumentError("molar masses must be positive"))
    return mass
end

function _eta_scale(T, x, p::Model)
    s3 = 0.0
    for i in eachindex(x)
        d = p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        s3 += x[i] * p.m[i] * d^3
    end
    return (pi / 6.0) * NUMBER_DENSITY_FACTOR * s3
end

# Scalar or D4 kernel. rho is always mol/m^3; r is molecules/angstrom^3.
# Density-independent moment ratios remove the apparent 0/0 terms in A.6.
function _kernel(T, rho, x, p::Model)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    s0 = zero(T + rho + x[1])
    s1 = zero(s0)
    s2 = zero(s0)
    s3 = zero(s0)
    for i in 1:n
        w = x[i] * p.m[i]
        s0 += w
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end
    r = rho * NUMBER_DENSITY_FACTOR
    eta = (pi / 6.0) * r * s3
    u = 1.0 - eta
    shape1 = s1 * s2 / (s0 * s3)
    shape2 = s2^3 / (s0 * s3^2)

    ahs = 3.0 * shape1 * eta / u +
          shape2 * eta / u^2 +
          (shape2 - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * shape1 * eta / u^2 +
          shape2 * eta^2 * (3.0 - eta) / u^3

    ahc = s0 * ahs
    zhc = s0 * zhs
    for i in 1:n
        q = 0.5 * d[i] * s2 / s3
        delta = eta / u + 3.0 * q * eta / u^2 +
                2.0 * q^2 * eta^2 / u^3
        g = 1.0 + delta
        eta_g_eta = eta / u^2 +
            3.0 * q * (eta / u^2 + 2.0 * eta^2 / u^3) +
            2.0 * q^2 * (2.0 * eta^2 / u^3 + 3.0 * eta^3 / u^4)
        w = x[i] * (p.m[i] - 1.0)
        ahc -= w * log1p(delta)
        zhc -= w * eta_g_eta / g
    end

    f1 = (s0 - 1.0) / s0
    f2 = (s0 - 1.0) * (s0 - 2.0) / s0^2
    I1 = zero(s0)
    I2 = zero(s0)
    J1 = zero(s0)
    J2 = zero(s0)
    for j in 6:-1:0
        a = A0[j + 1] + f1 * A1[j + 1] + f2 * A2[j + 1]
        b = B0[j + 1] + f1 * B1[j + 1] + f2 * B2[j + 1]
        I1 = I1 * eta + a
        I2 = I2 * eta + b
        J1 = J1 * eta + (j + 1) * a
        J2 = J2 * eta + (j + 1) * b
    end

    F = (8.0 * eta - 2.0 * eta^2) / u^4
    G = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u^2 * (2.0 - eta)^2)
    Fprime = (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5
    Gprime = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
             (u^3 * (2.0 - eta)^3)
    C1 = 1.0 / (1.0 + s0 * F + (1.0 - s0) * G)
    C2 = -C1^2 * (s0 * Fprime + (1.0 - s0) * Gprime)

    S1 = zero(s0)
    S2 = zero(s0)
    for i in 1:n, j in 1:n
        sij = 0.5 * (p.sigma[i] + p.sigma[j])
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
              (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        S1 += w * eij
        S2 += w * eij^2
    end
    ad = -2.0 * pi * r * I1 * S1 - pi * r * s0 * C1 * I2 * S2
    zd = -2.0 * pi * r * J1 * S1 -
         pi * r * s0 * (C1 * J2 + C2 * eta * I2) * S2
    return (a = ahc + ad, Z = 1.0 + zhc + zd, eta = eta)
end

function _raw(T, rho, x, p)
    xx = [_seed(x[i], i + 2) for i in eachindex(x)]
    q = _kernel(_seed(T, 1), _seed(rho, 2), xx, p)
    a = q.a.v
    z = q.Z.v
    ax = [q.a.g[i + 2] for i in eachindex(x)]
    projection = sum(x[i] * ax[i] for i in eachindex(x))
    mu = [a + z - 1.0 + ax[i] - projection for i in eachindex(x)]
    return (
        rho = rho, P = rho * R * T * z, Z = z, a = a,
        aT = q.a.g[1], arho = q.a.g[2], ax = ax, mu = mu,
        dp = R * T * (z + rho * q.Z.g[2]), eta = q.eta.v
    )
end

function _finite_raw(q)
    return all(isfinite, (q.rho, q.P, q.Z, q.a, q.aT, q.arho, q.dp, q.eta)) &&
           all(isfinite, q.mu) && all(isfinite, q.ax)
end

_opposite(a, b) =
    isfinite(a) && isfinite(b) && a != 0.0 && b != 0.0 &&
    (signbit(a) != signbit(b))

function _bracket_root(f, a, b, fa, fb;
                       ftol = 0.0, rtol = 3.0e-15, maxiter = 120)
    isfinite(fa) && isfinite(fb) || return NaN
    abs(fa) <= ftol && return a
    abs(fb) <= ftol && return b
    _opposite(fa, fb) || return NaN
    for iteration in 1:maxiter
        c = a + (b - a) / 2.0
        if c == a || c == b
            return abs(fa) < abs(fb) ? a : b
        end
        fc = f(c)
        isfinite(fc) || return NaN
        abs(fc) <= ftol && return c
        if _opposite(fa, fc)
            b, fb = c, fc
        else
            a, fa = c, fc
        end
        if b - a <= rtol * max(abs(a), abs(b), floatmin(Float64))
            return abs(fa) < abs(fb) ? a : b
        end
    end
    return abs(fa) < abs(fb) ? a : b
end

function _golden_minimum(f, a, b)
    c = (sqrt(5.0) - 1.0) / 2.0
    u = b - c * (b - a)
    v = a + c * (b - a)
    fu, fv = f(u), f(v)
    for iteration in 1:48
        isfinite(fu) && isfinite(fv) || return (NaN, NaN)
        if fu < fv
            b, v, fv = v, u, fu
            u = b - c * (b - a)
            fu = f(u)
        else
            a, u, fu = u, v, fv
            v = a + c * (b - a)
            fv = f(v)
        end
    end
    return fu < fv ? (u, fu) : (v, fv)
end

function _red_pressure(T, x, p, scale, eta)
    q = _kernel(T, eta / scale, x, p)
    return eta * q.Z
end

function _eta_point(T, x, p, scale, eta)
    rho = eta / scale
    q = _kernel(T, _seed(rho, 2), x, p)
    return eta * q.Z.v, q.Z.v + rho * q.Z.g[2]
end

# Dimensionless pressure is eta*Z. Stationary points partition density roots.
function _curve(T, x, p)
    scale = _eta_scale(T, x, p)
    isfinite(scale) && scale > 0.0 || return nothing
    grid = vcat(
        [0.0],
        exp.(collect(range(log(1.0e-12), log(0.08), length = 72))),
        collect(range(0.001, ETA_SEARCH_MAX, length = 220))
    )
    sort!(grid)
    unique!(grid)
    values = [_eta_point(T, x, p, scale, eta) for eta in grid]
    slopes = [v[2] for v in values]
    derivative(eta) = _eta_point(T, x, p, scale, eta)[2]
    spins = Float64[]

    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        fa, fb = slopes[i], slopes[i + 1]
        if isfinite(fa) && fa == 0.0 && a > 0.0
            push!(spins, a)
        elseif _opposite(fa, fb)
            eta = _bracket_root(derivative, a, b, fa, fb;
                                ftol = 1.0e-13, rtol = 2.0e-13)
            isfinite(eta) && push!(spins, eta)
        end
    end

    # A narrow pair of spinodals may fall between grid nodes near criticality.
    # Refine local positive minima (or negative maxima) of the pressure slope.
    for i in 2:(length(grid) - 1)
        left, middle, right = slopes[i - 1], slopes[i], slopes[i + 1]
        all(isfinite, (left, middle, right)) || continue
        orientation = 0.0
        if left > 0.0 && middle > 0.0 && right > 0.0 &&
           middle < left && middle < right
            orientation = 1.0
        elseif left < 0.0 && middle < 0.0 && right < 0.0 &&
               middle > left && middle > right
            orientation = -1.0
        end
        orientation == 0.0 && continue
        eta, value = _golden_minimum(
            z -> orientation * derivative(z), grid[i - 1], grid[i + 1])
        isfinite(eta) && isfinite(value) && value < 0.0 || continue
        for (a, b) in ((grid[i - 1], eta), (eta, grid[i + 1]))
            fa, fb = derivative(a), derivative(b)
            if _opposite(fa, fb)
                root = _bracket_root(derivative, a, b, fa, fb;
                                     ftol = 1.0e-13, rtol = 2.0e-13)
                isfinite(root) && push!(spins, root)
            end
        end
    end

    sort!(spins)
    unique!(spins)
    nodes = sort!(unique!(vcat(grid, spins)))
    red = [_red_pressure(T, x, p, scale, eta) for eta in nodes]
    return (scale = scale, nodes = nodes, red = red, spin = spins)
end

function _density_roots(T, P, x, p; curve = nothing)
    c = curve === nothing ? _curve(T, x, p) : curve
    out = NamedTuple[]
    c === nothing && return out
    target = P * c.scale / (R * T)
    isfinite(target) && target > 0.0 || return out
    residual(eta) = _red_pressure(T, x, p, c.scale, eta) - target
    candidates = Float64[]
    ftol = 2.0e-12 * target
    for i in 1:(length(c.nodes) - 1)
        a, b = c.nodes[i], c.nodes[i + 1]
        fa, fb = c.red[i] - target, c.red[i + 1] - target
        if isfinite(fa) && abs(fa) <= ftol
            push!(candidates, a)
        end
        if _opposite(fa, fb)
            eta = _bracket_root(residual, a, b, fa, fb; ftol = ftol)
            isfinite(eta) && push!(candidates, eta)
        end
    end
    if isfinite(c.red[end]) && abs(c.red[end] - target) <= ftol
        push!(candidates, c.nodes[end])
    end
    sort!(candidates)
    accepted = Float64[]
    for eta in candidates
        0.0 < eta < ETA_MAX || continue
        if !isempty(accepted) &&
           abs(eta - accepted[end]) <= 1.0e-8 * max(eta, accepted[end])
            continue
        end
        red, slope = _eta_point(T, x, p, c.scale, eta)
        all(isfinite, (red, slope)) || continue
        abs(red - target) <= 8.0e-8 * target || continue
        slope >= -1.0e-9 || continue
        rho = eta / c.scale
        q = _kernel(T, rho, x, p)
        all(isfinite, (rho, q.Z, q.a)) && q.Z > 0.0 || continue
        push!(accepted, eta)
        push!(out, (
            rho = rho, eta = eta, Z = q.Z, a = q.a,
            P = rho * R * T * q.Z, slope = slope
        ))
    end
    return out
end

function _pressure_failure(message)
    return (
        P_Pa = NaN, Z = NaN, Ares_J_mol = NaN,
        converged = false, message = message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT pressure at specified molar density.
Zero density returns the ideal-gas limit. Mechanical stability is not imposed.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    scale = _eta_scale(T, xx, p)
    isfinite(scale) && scale > 0.0 ||
        return _pressure_failure("Unrepresentable segment-density scale")
    eta = rho * scale
    isfinite(eta) && eta < ETA_MAX ||
        return _pressure_failure("Packing fraction reaches the close-packing limit")
    q = _kernel(T, rho, xx, p)
    P = rho * R * T * q.Z
    A = R * T * q.a
    all(isfinite, (P, q.Z, A)) ||
        return _pressure_failure("Nonfinite equation-of-state result")
    return (
        P_Pa = P, Z = q.Z, Ares_J_mol = A,
        converged = true, message = "ok"
    )
end

function _state_failure(n, message)
    return (
        rho_mol_m3 = NaN, rho_mass_kg_m3 = NaN, P_Pa = NaN,
        Z = NaN, Ares_J_mol = NaN, Hres_J_mol = NaN,
        Sres_J_mol_K = NaN, Sres_TP_J_mol_K = NaN,
        lnphi = fill(NaN, n), converged = false, message = message
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a homogeneous density root and return residual properties.
Sres_J_mol_K uses the fixed-T,V ideal-gas reference of the public table.
Sres_TP_J_mol_K uses the fixed-T,P reference of Appendix A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    mass = _masses(molar_mass_g_mol, length(xx))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    roots = _density_roots(T, P, xx, p)
    isempty(roots) &&
        return _state_failure(length(xx), "No admissible pressure root converged")
    index = 1
    if phase == "liquid"
        index = length(roots)
    elseif phase == "stable"
        g = [q.a + q.Z - 1.0 - log(q.Z) for q in roots]
        index = argmin(g)
    end
    q = _raw(T, roots[index].rho, xx, p)
    _finite_raw(q) && q.Z > 0.0 ||
        return _state_failure(length(xx), "Nonfinite state derivatives")
    abs(q.P - P) <= 1.0e-7 * P ||
        return _state_failure(length(xx), "Pressure closure failed")
    lnphi = q.mu .- log(q.Z)
    A = R * T * q.a
    H = R * T * (-T * q.aT + q.Z - 1.0)
    S = -R * (q.a + T * q.aT)
    STP = S + R * log(q.Z)
    density_mass = q.rho * sum(xx .* mass) / 1000.0
    all(isfinite, (A, H, S, STP, density_mass)) &&
        all(isfinite, lnphi) ||
        return _state_failure(length(xx), "Nonfinite residual properties")
    return (
        rho_mol_m3 = q.rho, rho_mass_kg_m3 = density_mass,
        P_Pa = q.P, Z = q.Z, Ares_J_mol = A, Hres_J_mol = H,
        Sres_J_mol_K = S, Sres_TP_J_mol_K = STP,
        lnphi = lnphi, converged = true, message = "ok"
    )
end

function _pure_model(p, i)
    return Model([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

function _pure_pair(T, P, p, curve)
    roots = _density_roots(T, P, [1.0], p; curve = curve)
    length(roots) >= 2 || return nothing
    vapor, liquid = first(roots), last(roots)
    liquid.rho > vapor.rho * (1.0 + 1.0e-7) || return nothing
    lv = vapor.a + vapor.Z - 1.0 - log(vapor.Z)
    ll = liquid.a + liquid.Z - 1.0 - log(liquid.Z)
    return (
        difference = ll - lv, P = P,
        rhoL = liquid.rho, rhoV = vapor.rho
    )
end

# Pure saturation uses overlapping stable density branches and equal fugacity.
function _saturation(T, p)
    x = [1.0]
    c = _curve(T, x, p)
    c === nothing && return nothing
    pressure_scale = R * T / c.scale
    boundaries = Float64[]
    for eta in c.spin
        P = pressure_scale * _red_pressure(T, x, p, c.scale, eta)
        isfinite(P) && P > 0.0 && push!(boundaries, P)
    end
    isempty(boundaries) && return nothing
    sort!(boundaries)
    unique!(boundaries)
    low = max(floatmin(Float64), first(boundaries) * 1.0e-12)
    pushfirst!(boundaries, low)
    trials = Float64[]
    for i in 1:(length(boundaries) - 1)
        append!(trials, exp.(collect(range(
            log(boundaries[i]), log(boundaries[i + 1]), length = 28))))
    end
    append!(trials, boundaries)
    sort!(trials)
    unique!(trials)
    previous = nothing
    for P in trials
        current = _pure_pair(T, P, p, c)
        current === nothing && continue
        if abs(current.difference) <= 3.0e-10
            return current
        end
        if previous !== nothing &&
           _opposite(previous.difference, current.difference)
            function objective(logP)
                q = _pure_pair(T, exp(logP), p, c)
                return q === nothing ? NaN : q.difference
            end
            lp = _bracket_root(
                objective, log(previous.P), log(current.P),
                previous.difference, current.difference;
                ftol = 2.0e-11, rtol = 3.0e-15)
            if isfinite(lp)
                q = _pure_pair(T, exp(lp), p, c)
                if q !== nothing && abs(q.difference) <= 2.0e-7
                    return q
                end
            end
        end
        previous = current
    end
    return nothing
end

function _fractions(w)
    if w >= 0.0
        e = exp(-w)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(w)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

# Unknowns are log(rho_liquid), log(rho_vapor), log(y1/y2).
# Residual chemical potentials avoid log(Z), permitting negative-pressure
# intermediate iterates. Only positive-pressure stable endpoints are accepted.
function _bubble_residual(u, T, x, p, liquid_scale)
    all(isfinite, u) || return nothing
    all(z -> -700.0 < z < 700.0, u) || return nothing
    rhoL, rhoV = exp(u[1]), exp(u[2])
    rhoL > rhoV * (1.0 + 1.0e-9) || return nothing
    y = _fractions(u[3])
    vapor_scale = _eta_scale(T, y, p)
    etaL, etaV = rhoL * liquid_scale, rhoV * vapor_scale
    isfinite(etaL) && isfinite(etaV) &&
        0.0 < etaL < ETA_MAX && 0.0 < etaV < ETA_MAX || return nothing
    l = _raw(T, rhoL, x, p)
    v = _raw(T, rhoV, y, p)
    _finite_raw(l) && _finite_raw(v) || return nothing
    residual = [
        (l.P - v.P) / (R * T * rhoV),
        log(x[1]) + u[1] + l.mu[1] - log(y[1]) - u[2] - v.mu[1],
        log(x[2]) + u[1] + l.mu[2] - log(y[2]) - u[2] - v.mu[2]
    ]
    all(isfinite, residual) || return nothing
    return (r = residual, l = l, v = v, y = y)
end

function _newton_bubble(initial, T, x, p, liquid_scale)
    u = copy(initial)
    current = _bubble_residual(u, T, x, p, liquid_scale)
    current === nothing && return nothing
    for iteration in 1:80
        error = maximum(abs.(current.r))
        error <= 2.0e-9 && return current
        J = zeros(3, 3)
        for k in 1:3
            h = 2.0e-5 * max(1.0, abs(u[k]) / 20.0)
            up, down = copy(u), copy(u)
            up[k] += h
            down[k] -= h
            plus = _bubble_residual(up, T, x, p, liquid_scale)
            minus = _bubble_residual(down, T, x, p, liquid_scale)
            if plus !== nothing && minus !== nothing
                J[:, k] = (plus.r .- minus.r) ./ (2.0 * h)
            elseif plus !== nothing
                J[:, k] = (plus.r .- current.r) ./ h
            elseif minus !== nothing
                J[:, k] = (current.r .- minus.r) ./ h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        step = try
            -(J \ current.r)
        catch error
            if error isa SingularException || error isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        divisor = max(1.0, abs(step[1]) / 1.5,
                      abs(step[2]) / 1.5, abs(step[3]) / 4.0)
        step ./= divisor
        accepted = false
        factor = 1.0
        for backtrack in 1:22
            trial_u = u .+ factor .* step
            trial = _bubble_residual(trial_u, T, x, p, liquid_scale)
            if trial !== nothing
                trial_error = maximum(abs.(trial.r))
                if trial_error < error * (1.0 - 1.0e-4 * factor) ||
                   trial_error <= 2.0e-9
                    u = trial_u
                    current = trial
                    accepted = true
                    break
                end
            end
            factor *= 0.5
        end
        if !accepted
            return error <= 1.0e-7 ? current : nothing
        end
    end
    return maximum(abs.(current.r)) <= 1.0e-7 ? current : nothing
end

function _bubble_failure(n, message)
    return (
        P_Pa = NaN, y_vapor = fill(NaN, n),
        rho_liquid_mol_m3 = NaN, rho_vapor_mol_m3 = NaN,
        converged = false, message = message
    )
end

function _verify_bubble(candidate, T, x, p, liquid_curve)
    l, v, y = candidate.l, candidate.v, candidate.y
    P = 0.5 * (l.P + v.P)
    isfinite(P) && P > 0.0 && l.dp > 0.0 && v.dp > 0.0 || return nothing
    l.rho > v.rho * (1.0 + 1.0e-7) || return nothing
    abs(l.P - v.P) <= 2.0e-7 * P || return nothing
    maximum(abs.(candidate.r[2:3])) <= 3.0e-7 || return nothing

    liquid_roots = _density_roots(T, P, x, p; curve = liquid_curve)
    vapor_roots = _density_roots(T, P, y, p)
    isempty(liquid_roots) && return nothing
    isempty(vapor_roots) && return nothing
    rl, rv = last(liquid_roots).rho, first(vapor_roots).rho
    abs(rl / l.rho - 1.0) <= 2.0e-5 || return nothing
    abs(rv / v.rho - 1.0) <= 2.0e-5 || return nothing
    rl > rv * (1.0 + 1.0e-7) || return nothing
    ll, vv = _raw(T, rl, x, p), _raw(T, rv, y, p)
    _finite_raw(ll) && _finite_raw(vv) &&
        ll.Z > 0.0 && vv.Z > 0.0 &&
        ll.dp > 0.0 && vv.dp > 0.0 || return nothing
    balance = [
        log(x[i]) + ll.mu[i] - log(ll.Z) -
        log(y[i]) - vv.mu[i] + log(vv.Z) for i in 1:2
    ]
    error = maximum(abs.(balance))
    error <= 1.0e-6 || return nothing
    return (
        P_Pa = P, y_vapor = y ./ sum(y),
        rho_liquid_mol_m3 = rl, rho_vapor_mol_m3 = rv,
        converged = true, message = "ok",
        max_log_fugacity_residual = error
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble calculation. Pure endpoints and one-component
saturation are supported. Success requires distinct stable density branches,
pressure closure, and component fugacity equality.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    n = length(x)
    _masses(molar_mass_g_mol, n)
    active = findall(z -> z > 0.0, x)
    if length(active) == 1
        i = active[1]
        sat = _saturation(T, _pure_model(p, i))
        sat === nothing &&
            return _bubble_failure(n, "No verified pure-fluid coexistence found")
        y = zeros(n)
        y[i] = 1.0
        return (
            P_Pa = sat.P, y_vapor = y,
            rho_liquid_mol_m3 = sat.rhoL,
            rho_vapor_mol_m3 = sat.rhoV,
            converged = true, message = "ok",
            max_log_fugacity_residual = abs(sat.difference)
        )
    end

    c = _curve(T, x, p)
    c === nothing &&
        return _bubble_failure(n, "Unrepresentable liquid density scale")
    pressure_scale = R * T / c.scale
    isfinite(pressure_scale) && pressure_scale > 0.0 ||
        return _bubble_failure(n, "Unrepresentable pressure scale")

    trials = Float64[]
    saturations = [_saturation(T, _pure_model(p, i)) for i in 1:2]
    estimate = 0.0
    for i in 1:2
        if saturations[i] !== nothing
            estimate += x[i] * saturations[i].P
        end
    end
    if estimate > 0.0
        append!(trials, [estimate, 0.3 * estimate, 3.0 * estimate])
    end
    for s in saturations
        s !== nothing && push!(trials, s.P)
    end
    for eta in c.spin
        P = pressure_scale * _red_pressure(T, x, p, c.scale, eta)
        if isfinite(P) && P > 0.0
            append!(trials, [0.8 * P, 1.05 * P])
        end
    end
    append!(trials, pressure_scale .* exp.(collect(
        range(-28.0, log(10.0), length = 30))))

    unique_trials = Float64[]
    for P in trials
        isfinite(P) && P > 0.0 || continue
        any(Q -> abs(log(P) - log(Q)) < 1.0e-9, unique_trials) && continue
        push!(unique_trials, P)
    end

    logratio = log(x[1]) - log(x[2])
    for P in unique_trials
        liquid_roots = _density_roots(T, P, x, p; curve = c)
        isempty(liquid_roots) && continue
        rhoL = last(liquid_roots).rho
        l = _raw(T, rhoL, x, p)
        _finite_raw(l) && l.Z > 0.0 || continue
        ideal_ratio = logratio + l.mu[1] - l.mu[2]
        energetic_ratio = logratio +
            (p.m[2] * p.epsilon[2] - p.m[1] * p.epsilon[1]) / T
        guesses = unique([clamp(ideal_ratio, -650.0, 650.0),
                          clamp(energetic_ratio, -650.0, 650.0),
                          clamp(logratio, -650.0, 650.0)])
        for w in guesses
            y = _fractions(w)
            vapor_roots = _density_roots(T, P, y, p)
            rhoV = isempty(vapor_roots) ? P / (R * T) : first(vapor_roots).rho
            vapor_scale = _eta_scale(T, y, p)
            isfinite(vapor_scale) && vapor_scale > 0.0 || continue
            rhoV = min(rhoV, 0.8 * rhoL, 0.15 / vapor_scale)
            isfinite(rhoV) && rhoV > 0.0 || continue
            candidate = _newton_bubble(
                [log(rhoL), log(rhoV), w], T, x, p, c.scale)
            candidate === nothing && continue
            result = _verify_bubble(candidate, T, x, p, c)
            result !== nothing && return result
        end
    end
    return _bubble_failure(n, "No distinct, verified vapor-liquid solution converged")
end

end