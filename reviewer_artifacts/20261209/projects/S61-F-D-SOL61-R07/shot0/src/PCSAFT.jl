module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0))
const ETA_SEARCH_MAX = ETA_LIMIT * (1.0 - 1.0e-8)

# Gross and Sadowski (2001), Table 1. Tuple indices correspond to i + 1.
const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891,
    -26.547362491, 97.759208784, -159.59154087, 91.297774084
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259,
    21.419793629, -65.255885330, 83.318680481, -33.746922930
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728,
    -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485,
    -21.003576815, 26.855641363, 206.55133841, -355.60235612
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390,
    -17.215471648, 192.67226447, -161.82646165, -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530,
    20.642075974, -38.804430052, 93.626774077, -29.666905585
)

struct NumericalFailure <: Exception
    message::String
end

Base.showerror(io::IO, err::NumericalFailure) = print(io, err.message)

# Four independent directions: T, molar density, x_1, x_2.
# Composition derivatives deliberately do not impose sum(x) = 1.
struct Jet <: Number
    v::Float64
    g::NTuple{4,Float64}
end

Jet(v::Real) = Jet(Float64(v), (0.0, 0.0, 0.0, 0.0))

_seed(v::Real, direction::Int) =
    Jet(Float64(v), ntuple(i -> i == direction ? 1.0 : 0.0, 4))

_value(v::Real) = Float64(v)
_value(v::Jet) = v.v

Base.zero(::Jet) = Jet(0.0)
Base.one(::Jet) = Jet(1.0)
Base.zero(::Type{Jet}) = Jet(0.0)
Base.one(::Type{Jet}) = Jet(1.0)

Base.:+(a::Jet, b::Jet) =
    Jet(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], 4))
Base.:+(a::Jet, b::Real) = Jet(a.v + Float64(b), a.g)
Base.:+(a::Real, b::Jet) = b + a

Base.:-(a::Jet) = Jet(-a.v, ntuple(i -> -a.g[i], 4))
Base.:-(a::Jet, b::Jet) =
    Jet(a.v - b.v, ntuple(i -> a.g[i] - b.g[i], 4))
Base.:-(a::Jet, b::Real) = Jet(a.v - Float64(b), a.g)
Base.:-(a::Real, b::Jet) =
    Jet(Float64(a) - b.v, ntuple(i -> -b.g[i], 4))

Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v, ntuple(i -> a.g[i] * b.v + a.v * b.g[i], 4))
Base.:*(a::Jet, b::Real) =
    Jet(a.v * Float64(b), ntuple(i -> a.g[i] * Float64(b), 4))
Base.:*(a::Real, b::Jet) = b * a

function Base.:/(a::Jet, b::Jet)
    q = a.v / b.v
    return Jet(q, ntuple(i -> (a.g[i] - q * b.g[i]) / b.v, 4))
end
Base.:/(a::Jet, b::Real) =
    Jet(a.v / Float64(b), ntuple(i -> a.g[i] / Float64(b), 4))
Base.:/(a::Real, b::Jet) = Jet(a) / b

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n < 0 && return Jet(1.0) / (a ^ (-n))
    v = a.v ^ n
    factor = n * a.v ^ (n - 1)
    return Jet(v, ntuple(i -> factor * a.g[i], 4))
end

function Base.exp(a::Jet)
    v = exp(a.v)
    return Jet(v, ntuple(i -> v * a.g[i], 4))
end

Base.log(a::Jet) = Jet(log(a.v), ntuple(i -> a.g[i] / a.v, 4))
Base.log1p(a::Jet) =
    Jet(log1p(a.v), ntuple(i -> a.g[i] / (1.0 + a.v), 4))

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    mix1::Matrix{Float64}
    mix2::Matrix{Float64}
end

function _scalar(value, name::String; allow_zero::Bool=false)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    result = Float64(value)
    isfinite(result) || throw(ArgumentError("$name must be finite"))
    valid = allow_zero ? result >= 0.0 : result > 0.0
    valid || throw(ArgumentError(
        allow_zero ? "$name must be nonnegative" : "$name must be positive"
    ))
    return result
end

function _vector(value, name::String)
    (value isa AbstractVector || value isa Tuple) ||
        throw(ArgumentError("$name must be a vector or tuple"))
    result = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$name must contain real numeric values"))
    end
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite values"))
    return result
end

function _parameters(m, sigma, epsilon, kij; mass=nothing)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter lengths must agree"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v >= 0.0, ee) ||
        throw(ArgumentError("all epsilon_K values must be nonnegative"))

    masses = mass === nothing ? zeros(n) : _vector(mass, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar mass length must match component count"))
    if mass !== nothing
        all(v -> v > 0.0, masses) ||
            throw(ArgumentError("all molar masses must be positive"))
    end

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    kk = try
        Float64.(kij)
    catch
        throw(ArgumentError("kij must contain real numeric values"))
    end
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        for j in 1:n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    mix1 = zeros(n, n)
    mix2 = zeros(n, n)
    for i in 1:n, j in 1:n
        interaction = i == j ? 0.0 : 0.5 * (kk[i, j] + kk[j, i])
        sigma_ij = 0.5 * (ss[i] + ss[j])
        epsilon_ij = sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - interaction)
        factor = mm[i] * mm[j] * sigma_ij ^ 3
        mix1[i, j] = factor * epsilon_ij
        mix2[i, j] = factor * epsilon_ij ^ 2
    end
    return Model(mm, ss, ee, masses, mix1, mix2)
end

function _composition(x, n::Int)
    xx = _vector(x, "composition")
    length(xx) == n ||
        throw(ArgumentError("composition length must match component count"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    total = sum(xx)
    total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one"))
    return xx ./ total
end

function _phase(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    result = lowercase(String(phase))
    result in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return result
end

# Reduced residual Helmholtz energy and an analytic density derivative.
# The ratio form of the hard-sphere expression removes 0/0 at rho = 0.
function _kernel(T, rho, x, model::Model)
    n = length(model.m)
    d = [
        model.sigma[i] *
        (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in 1:n
    ]
    s0 = zero(T + rho + x[1])
    s1 = zero(s0)
    s2 = zero(s0)
    s3 = zero(s0)
    for i in 1:n
        weight = x[i] * model.m[i]
        s0 += weight
        s1 += weight * d[i]
        s2 += weight * d[i] ^ 2
        s3 += weight * d[i] ^ 3
    end
    if !isfinite(_value(s3)) || _value(s3) <= 0.0 ||
       !isfinite(_value(s0)) || _value(s0) <= 0.0
        throw(NumericalFailure("invalid or overflowing segment moments"))
    end

    number_density = rho * NUMBER_DENSITY_FACTOR
    eta = (pi / 6.0) * number_density * s3
    ev = _value(eta)
    if !isfinite(ev) || ev < 0.0 || ev >= ETA_LIMIT
        throw(NumericalFailure("packing fraction is outside the admissible range"))
    end
    u = 1.0 - eta
    b = s1 * s2 / (s0 * s3)
    c = s2 ^ 3 / (s0 * s3 ^ 2)
    q2 = s2 / s3

    a_hs = 3.0 * b * eta / u +
           c * eta / u ^ 2 +
           (c - 1.0) * log1p(-eta)
    z_hs = eta / u +
           3.0 * b * eta / u ^ 2 +
           c * eta ^ 2 * (3.0 - eta) / u ^ 3

    chain_a = zero(s0)
    chain_z = zero(s0)
    for i in 1:n
        w = 0.5 * d[i]
        term1 = 3.0 * w * q2 * eta / u ^ 2
        term2 = 2.0 * w ^ 2 * q2 ^ 2 * eta ^ 2 / u ^ 3
        g_minus_one = eta / u + term1 + term2
        g = 1.0 + g_minus_one
        eta_dg = eta / u ^ 2 +
                 term1 * (1.0 + 2.0 * eta / u) +
                 term2 * (2.0 + 3.0 * eta / u)
        weight = x[i] * (model.m[i] - 1.0)
        chain_a += weight * log1p(g_minus_one)
        chain_z += weight * eta_dg / g
    end
    a_hc = s0 * a_hs - chain_a
    z_hc = s0 * z_hs - chain_z

    f1 = (s0 - 1.0) / s0
    f2 = f1 * (s0 - 2.0) / s0
    i1 = zero(s0 + eta)
    i2 = zero(s0 + eta)
    j1 = zero(s0 + eta)
    j2 = zero(s0 + eta)
    for degree in 6:-1:0
        k = degree + 1
        ai = A0[k] + f1 * A1[k] + f2 * A2[k]
        bi = B0[k] + f1 * B1[k] + f2 * B2[k]
        i1 = i1 * eta + ai
        i2 = i2 * eta + bi
        j1 = j1 * eta + k * ai
        j2 = j2 * eta + k * bi
    end

    v = 2.0 - eta
    f = (8.0 * eta - 2.0 * eta ^ 2) / u ^ 4
    h = (20.0 * eta - 27.0 * eta ^ 2 +
         12.0 * eta ^ 3 - 2.0 * eta ^ 4) / (u ^ 2 * v ^ 2)
    c1 = 1.0 / (1.0 + s0 * f + (1.0 - s0) * h)
    f_prime = (-4.0 * eta ^ 2 + 20.0 * eta + 8.0) / u ^ 5
    h_prime = (2.0 * eta ^ 3 + 12.0 * eta ^ 2 -
               48.0 * eta + 40.0) / (u ^ 3 * v ^ 3)
    c2 = -c1 ^ 2 * (s0 * f_prime + (1.0 - s0) * h_prime)

    energy1 = zero(s0)
    energy2 = zero(s0)
    for i in 1:n, j in 1:n
        pair_weight = x[i] * x[j]
        energy1 += pair_weight * model.mix1[i, j]
        energy2 += pair_weight * model.mix2[i, j]
    end
    energy1 /= T
    energy2 /= T ^ 2

    a_disp = -2.0 * pi * number_density * i1 * energy1 -
             pi * number_density * s0 * c1 * i2 * energy2
    z_disp = -2.0 * pi * number_density * j1 * energy1 -
             pi * number_density * s0 *
             (c1 * j2 + c2 * eta * i2) * energy2

    return (
        a=a_hc + a_disp,
        Z=1.0 + z_hc + z_disp,
        eta=eta,
        a_hc=a_hc,
        a_disp=a_disp
    )
end

function _density_coefficient(T::Float64, x, model::Model)
    s3 = 0.0
    for i in eachindex(x)
        di = model.sigma[i] *
             (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        s3 += x[i] * model.m[i] * di ^ 3
    end
    result = (pi / 6.0) * NUMBER_DENSITY_FACTOR * s3
    isfinite(result) && result > 0.0 ||
        throw(NumericalFailure("density conversion exceeds the numerical range"))
    return result
end

function _thermo(T::Float64, rho::Float64, x, model::Model)
    xd = [_seed(x[i], i + 2) for i in eachindex(x)]
    result = _kernel(_seed(T, 1), _seed(rho, 2), xd, model)
    a = result.a
    z = result.Z.v
    if !isfinite(a.v) || !all(isfinite, a.g) ||
       !isfinite(z) || z <= 0.0
        throw(NumericalFailure("nonfinite energy or nonpositive compressibility"))
    end

    logz = log(z)
    weighted_derivative = sum(x[i] * a.g[i + 2] for i in eachindex(x))
    lnphi = [
        a.v + z - 1.0 + a.g[i + 2] - weighted_derivative - logz
        for i in eachindex(x)
    ]
    pressure = R * T * rho * z
    dpdrho = R * T * (z + rho * result.Z.g[2])
    ares = R * T * a.v
    hres = R * T * (-T * a.g[1] + z - 1.0)
    sres_vt = -R * (T * a.g[1] + a.v)
    sres_pt = sres_vt + R * logz
    gres = R * T * (a.v + z - 1.0 - logz)
    mass_density = rho * sum(x[i] * model.mass[i] for i in eachindex(x)) / 1000.0

    all(isfinite, lnphi) &&
    all(isfinite, (pressure, dpdrho, ares, hres, sres_vt, sres_pt, gres,
                   mass_density)) ||
        throw(NumericalFailure("thermodynamic properties exceed the numerical range"))

    return (
        P_Pa=pressure,
        rho_mol_m3=rho,
        rho_mass_kg_m3=mass_density,
        Z=z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres_vt,
        Sres_PT_J_mol_K=sres_pt,
        Gres_J_mol=gres,
        lnphi=lnphi,
        a_dimensionless=a.v,
        da_dT=a.g[1],
        dP_drho=dpdrho,
        eta=result.eta.v,
        converged=true,
        status="ok"
    )
end

function _state_failure(n::Int, message::String)
    return (
        P_Pa=NaN,
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN,
        Gres_J_mol=NaN,
        lnphi=fill(NaN, n),
        converged=false,
        status=message
    )
end

function _pressure_failure(message::String)
    return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
            converged=false, status=message)
end

function _bubble_failure(n::Int, message::String)
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        status=message
    )
end

# Bracket-preserving secant iterations with regular bisection steps.
function _bracket_root(f, left::Float64, right::Float64;
                       ftol::Float64=0.0, xtol::Float64=2.0e-13,
                       maxiter::Int=180)
    a, b = left, right
    fa, fb = f(a), f(b)
    all(isfinite, (fa, fb)) ||
        throw(NumericalFailure("nonfinite values in a root bracket"))
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(NumericalFailure("root interval does not bracket a sign change"))
    best = abs(fa) < abs(fb) ? a : b
    best_error = min(abs(fa), abs(fb))
    for iteration in 1:maxiter
        candidate = 0.5 * (a + b)
        denominator = fb - fa
        if iteration % 4 != 0 && isfinite(denominator) && denominator != 0.0
            secant = a - (fa / denominator) * (b - a)
            if isfinite(secant) && a < secant < b
                candidate = secant
            end
        end
        fc = f(candidate)
        isfinite(fc) ||
            throw(NumericalFailure("nonfinite value during root refinement"))
        if abs(fc) < best_error
            best, best_error = candidate, abs(fc)
        end
        abs(fc) <= ftol && return candidate
        if signbit(fc) == signbit(fa)
            a, fa = candidate, fc
        else
            b, fb = candidate, fc
        end
        if b - a <= xtol * max(abs(a), abs(b), 1.0e-16)
            return best
        end
    end
    return best
end

function _golden_minimum(f, left::Float64, right::Float64)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a, b = left, right
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc, fd = f(c), f(d)
    for iteration in 1:64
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

function _deduplicate(values::Vector{Float64}; rtol::Float64=1.0e-9)
    isempty(values) && return values
    sort!(values)
    answer = Float64[values[1]]
    for value in values[2:end]
        tolerance = rtol * max(abs(value), abs(answer[end]), 1.0e-12)
        if abs(value - answer[end]) > tolerance
            push!(answer, value)
        end
    end
    return answer
end

struct Isotherm
    T::Float64
    x::Vector{Float64}
    model::Model
    coefficient::Float64
    bounds::Vector{Float64}
    pressures::Vector{Float64}
end

function _pressure_eta(T::Float64, x, model::Model, coefficient::Float64,
                       eta::Float64)
    rho = eta / coefficient
    result = _kernel(T, rho, x, model)
    pressure = R * T * rho * result.Z
    isfinite(pressure) ||
        throw(NumericalFailure("nonfinite pressure on the isotherm"))
    return pressure
end

_pressure_eta(iso::Isotherm, eta::Float64) =
    _pressure_eta(iso.T, iso.x, iso.model, iso.coefficient, eta)

function _slope_eta(T::Float64, x, model::Model, coefficient::Float64,
                    eta::Float64)
    rho = eta / coefficient
    result = _kernel(T, _seed(rho, 2), x, model)
    z = result.Z
    slope = (R * T / coefficient) * (z.v + rho * z.g[2])
    isfinite(slope) ||
        throw(NumericalFailure("nonfinite pressure derivative on the isotherm"))
    return slope
end

function _isotherm(T::Float64, x::Vector{Float64}, model::Model)
    coefficient = _density_coefficient(T, x, model)
    grid = vcat(
        [0.0],
        exp.(collect(range(log(1.0e-16), log(0.05); length=90))),
        collect(range(0.0005, ETA_SEARCH_MAX; length=421))
    )
    sort!(grid)
    unique!(grid)
    derivative(eta) = _slope_eta(T, x, model, coefficient, eta)
    slopes = [derivative(eta) for eta in grid]
    turns = Float64[]
    slope_tolerance = 1.0e-11 * R * T / coefficient

    for i in 1:(length(grid) - 1)
        if slopes[i] == 0.0
            push!(turns, grid[i])
        elseif slopes[i + 1] == 0.0
            push!(turns, grid[i + 1])
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(turns, _bracket_root(
                derivative, grid[i], grid[i + 1]; ftol=slope_tolerance
            ))
        end
    end

    # A local derivative minimum can expose a narrow subcritical loop
    # even when both spinodals lie between ordinary sampling points.
    for i in 2:(length(grid) - 1)
        if slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1] &&
           slopes[i - 1] > 0.0 && slopes[i + 1] > 0.0
            location, minimum_value =
                _golden_minimum(derivative, grid[i - 1], grid[i + 1])
            if isfinite(minimum_value) && minimum_value < 0.0
                push!(turns, _bracket_root(
                    derivative, grid[i - 1], location; ftol=slope_tolerance
                ))
                push!(turns, _bracket_root(
                    derivative, location, grid[i + 1]; ftol=slope_tolerance
                ))
            end
        end
    end

    turns = _deduplicate(turns)
    filter!(eta -> 0.0 < eta < ETA_SEARCH_MAX, turns)
    bounds = vcat([0.0], turns, [ETA_SEARCH_MAX])
    pressures = [
        _pressure_eta(T, x, model, coefficient, eta)
        for eta in bounds
    ]
    return Isotherm(T, copy(x), model, coefficient, bounds, pressures)
end

function _density_roots(iso::Isotherm, pressure::Float64)
    roots = Float64[]
    refine_tolerance = max(1.0e-9, 5.0e-11 * pressure)
    acceptance_tolerance = max(1.0e-6, 2.0e-8 * pressure)
    minimum_slope = 1.0e-10 * R * iso.T / iso.coefficient
    objective(eta) = _pressure_eta(iso, eta) - pressure

    for i in 1:(length(iso.bounds) - 1)
        left, right = iso.bounds[i], iso.bounds[i + 1]
        fl = iso.pressures[i] - pressure
        fr = iso.pressures[i + 1] - pressure
        eta = NaN
        if fl == 0.0
            eta = left
        elseif fr == 0.0
            eta = right
        elseif signbit(fl) != signbit(fr)
            eta = _bracket_root(
                objective, left, right; ftol=refine_tolerance
            )
        end
        if isfinite(eta) && eta > 0.0
            residual = abs(objective(eta))
            slope = _slope_eta(
                iso.T, iso.x, iso.model, iso.coefficient, eta
            )
            if residual <= acceptance_tolerance && slope > minimum_slope
                push!(roots, eta / iso.coefficient)
            end
        end
    end
    return _deduplicate(roots; rtol=1.0e-8)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _scalar(T_K, "T_K")
    rho = _scalar(rho_mol_m3, "rho_mol_m3"; allow_zero=true)
    model = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    coefficient = _density_coefficient(T, xx, model)
    eta = rho * coefficient
    isfinite(eta) && eta < ETA_LIMIT ||
        throw(ArgumentError("density exceeds the close-packing bound"))
    try
        result = _kernel(T, rho, xx, model)
        pressure = R * T * rho * result.Z
        ares = R * T * result.a
        all(isfinite, (pressure, result.Z, ares)) ||
            throw(NumericalFailure("nonfinite fixed-density properties"))
        return (
            P_Pa=pressure, Z=result.Z, Ares_J_mol=ares,
            converged=true, status="ok"
        )
    catch err
        err isa NumericalFailure || rethrow()
        return _pressure_failure(sprint(showerror, err))
    end
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _scalar(T_K, "T_K")
    pressure = _scalar(P_Pa, "P_Pa")
    model = _parameters(
        m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol
    )
    xx = _composition(x, length(model.m))
    ph = _phase(phase)
    try
        iso = _isotherm(T, xx, model)
        roots = _density_roots(iso, pressure)
        isempty(roots) && return _state_failure(
            length(xx), "no admissible mechanically stable pressure root"
        )
        selected = if ph == "vapor"
            roots[1]
        elseif ph == "liquid"
            roots[end]
        else
            gibbs = Float64[]
            for rho in roots
                result = _kernel(T, rho, xx, model)
                push!(gibbs, result.a + result.Z - 1.0 - log(result.Z))
            end
            roots[argmin(gibbs)]
        end
        state = _thermo(T, selected, xx, model)
        return merge(state, (phase=ph, root_count=length(roots)))
    catch err
        err isa NumericalFailure || rethrow()
        return _state_failure(length(xx), sprint(showerror, err))
    end
end

function _single_component(model::Model, index::Int)
    return Model(
        [model.m[index]], [model.sigma[index]], [model.epsilon[index]],
        [model.mass[index]],
        reshape([model.mix1[index, index]], 1, 1),
        reshape([model.mix2[index, index]], 1, 1)
    )
end

function _saturation_states(iso::Isotherm, pressure::Float64)
    roots = _density_roots(iso, pressure)
    length(roots) >= 2 || return nothing
    try
        liquid = _thermo(iso.T, roots[end], iso.x, iso.model)
        vapor = _thermo(iso.T, roots[1], iso.x, iso.model)
        return (
            liquid=liquid, vapor=vapor,
            residual=liquid.lnphi[1] - vapor.lnphi[1]
        )
    catch err
        err isa NumericalFailure || rethrow()
        return nothing
    end
end

function _pure_saturation(T::Float64, model::Model)
    length(model.m) == 1 ||
        throw(ArgumentError("internal saturation calculation requires one component"))
    iso = _isotherm(T, [1.0], model)
    length(iso.bounds) >= 4 || return nothing
    pmax = iso.pressures[2]
    pmin = iso.pressures[end - 1]
    lower_boundary = max(0.0, pmin)
    isfinite(pmax) && pmax > lower_boundary || return nothing
    span = pmax - lower_boundary
    upper = pmax - 1.0e-7 * span
    lower = lower_boundary > 0.0 ?
            lower_boundary + 1.0e-7 * span :
            max(upper * 1.0e-13, 1.0e-12)
    0.0 < lower < upper || return nothing

    function objective(log_pressure)
        states = _saturation_states(iso, exp(log_pressure))
        return states === nothing ? NaN : states.residual
    end

    previous_log = NaN
    previous_value = NaN
    solution_log = NaN
    for log_pressure in range(log(lower), log(upper); length=65)
        value = objective(log_pressure)
        isfinite(value) || continue
        if abs(value) <= 1.0e-9
            solution_log = log_pressure
            break
        elseif isfinite(previous_value) &&
               signbit(value) != signbit(previous_value)
            solution_log = _bracket_root(
                objective, previous_log, log_pressure; ftol=5.0e-10
            )
            break
        end
        previous_log, previous_value = log_pressure, value
    end
    isfinite(solution_log) || return nothing
    pressure = exp(solution_log)
    states = _saturation_states(iso, pressure)
    states === nothing && return nothing
    abs(states.residual) <= 5.0e-8 || return nothing
    states.liquid.rho_mol_m3 >
        states.vapor.rho_mol_m3 * (1.0 + 1.0e-6) || return nothing
    return (
        P=pressure,
        rhoL=states.liquid.rho_mol_m3,
        rhoV=states.vapor.rho_mol_m3
    )
end

# Compute both fractions separately to retain tiny positive components.
function _fraction_pair(logit::Float64)
    if logit >= 0.0
        t = exp(-logit)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(logit)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _bubble_residual(q::Vector{Float64}, T::Float64,
                          x::Vector{Float64}, model::Model,
                          liquid_coefficient::Float64)
    all(isfinite, q) || return nothing
    all(v -> abs(v) < 700.0, q) || return nothing
    rhoL, rhoV = exp(q[1]), exp(q[2])
    rhoL > rhoV * (1.0 + 1.0e-7) || return nothing
    y = _fraction_pair(q[3])
    all(v -> v > 0.0, y) || return nothing
    try
        vapor_coefficient = _density_coefficient(T, y, model)
        0.0 < rhoL * liquid_coefficient < ETA_SEARCH_MAX || return nothing
        0.0 < rhoV * vapor_coefficient < ETA_SEARCH_MAX || return nothing
        liquid = _thermo(T, rhoL, x, model)
        vapor = _thermo(T, rhoV, y, model)
        liquid.P_Pa > 0.0 && vapor.P_Pa > 0.0 || return nothing
        pressure_residual = log(liquid.P_Pa) - log(vapor.P_Pa)
        residual = [
            pressure_residual,
            log(x[1]) + liquid.lnphi[1] -
                log(y[1]) - vapor.lnphi[1] + pressure_residual,
            log(x[2]) + liquid.lnphi[2] -
                log(y[2]) - vapor.lnphi[2] + pressure_residual
        ]
        all(isfinite, residual) || return nothing
        return (r=residual, liquid=liquid, vapor=vapor, y=y)
    catch err
        err isa NumericalFailure || rethrow()
        return nothing
    end
end

function _bubble_newton(initial::Vector{Float64}, T::Float64,
                        x::Vector{Float64}, model::Model,
                        liquid_coefficient::Float64)
    q = copy(initial)
    current = _bubble_residual(q, T, x, model, liquid_coefficient)
    current === nothing && return nothing

    for iteration in 1:90
        error = norm(current.r, Inf)
        if error <= 2.0e-9
            return merge(current, (iterations=iteration,))
        end

        jacobian = zeros(3, 3)
        for column in 1:3
            step_size = 1.0e-5 * max(1.0, abs(q[column]))
            qp, qm = copy(q), copy(q)
            qp[column] += step_size
            qm[column] -= step_size
            plus = _bubble_residual(qp, T, x, model, liquid_coefficient)
            minus = _bubble_residual(qm, T, x, model, liquid_coefficient)
            if plus !== nothing && minus !== nothing
                jacobian[:, column] .= (plus.r .- minus.r) ./ (2.0 * step_size)
            elseif plus !== nothing
                jacobian[:, column] .= (plus.r .- current.r) ./ step_size
            elseif minus !== nothing
                jacobian[:, column] .= (current.r .- minus.r) ./ step_size
            else
                return nothing
            end
        end
        all(isfinite, jacobian) || return nothing

        decomposition = svd(jacobian)
        largest = maximum(decomposition.S)
        isfinite(largest) && largest > 0.0 || return nothing
        inverse_singular = [
            s > largest * 1.0e-12 ? 1.0 / s : 0.0
            for s in decomposition.S
        ]
        direction = -decomposition.Vt' *
                    (inverse_singular .* (decomposition.U' * current.r))
        all(isfinite, direction) || return nothing
        limiter = max(
            1.0, abs(direction[1]) / 0.9,
            abs(direction[2]) / 0.9, abs(direction[3]) / 3.0
        )
        direction ./= limiter

        accepted = false
        for mode in 1:2
            if mode == 2
                gradient = jacobian' * current.r
                gradient_norm = norm(gradient, Inf)
                isfinite(gradient_norm) && gradient_norm > 0.0 || return nothing
                direction = -0.2 .* gradient ./ gradient_norm
            end
            alpha = 1.0
            for attempt in 1:24
                trial_q = q .+ alpha .* direction
                trial = _bubble_residual(
                    trial_q, T, x, model, liquid_coefficient
                )
                if trial !== nothing &&
                   (norm(trial.r, Inf) < error * (1.0 - 1.0e-4 * alpha) ||
                    norm(trial.r, Inf) <= 2.0e-9)
                    q, current = trial_q, trial
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return norm(current.r, Inf) <= 2.0e-8 ?
           merge(current, (iterations=90,)) : nothing
end

function _certify_bubble(solution, liquid_iso::Isotherm)
    liquid, vapor = solution.liquid, solution.vapor
    norm(solution.r, Inf) <= 5.0e-8 || return nothing
    liquid.rho_mol_m3 >
        vapor.rho_mol_m3 * (1.0 + 1.0e-6) || return nothing
    minimum_slope = 1.0e-10 * R * liquid_iso.T
    liquid.dP_drho > minimum_slope &&
        vapor.dP_drho > minimum_slope || return nothing
    pressure = 0.5 * (liquid.P_Pa + vapor.P_Pa)
    pressure > 0.0 && isfinite(pressure) || return nothing

    liquid_roots = _density_roots(liquid_iso, pressure)
    vapor_iso = _isotherm(
        liquid_iso.T, solution.y, liquid_iso.model
    )
    vapor_roots = _density_roots(vapor_iso, pressure)
    isempty(liquid_roots) && return nothing
    isempty(vapor_roots) && return nothing
    isapprox(liquid.rho_mol_m3, liquid_roots[end]; rtol=2.0e-5, atol=1.0e-6) ||
        return nothing
    isapprox(vapor.rho_mol_m3, vapor_roots[1]; rtol=2.0e-5, atol=1.0e-6) ||
        return nothing

    return (
        P_Pa=pressure,
        y_vapor=copy(solution.y),
        rho_liquid_mol_m3=liquid.rho_mol_m3,
        rho_vapor_mol_m3=vapor.rho_mol_m3,
        converged=true,
        status="ok",
        iterations=solution.iterations,
        equilibrium_residual=norm(solution.r, Inf)
    )
end

function _binary_bubble(T::Float64, x::Vector{Float64}, model::Model)
    liquid_iso = _isotherm(T, x, model)
    pressure_scale = R * T / liquid_iso.coefficient
    log_volatility = zeros(2)

    # These estimates only initialize the nonlinear solve. All accepted
    # pressures and compositions are calculated from the PC-SAFT kernel.
    for i in 1:2
        pure = _single_component(model, i)
        saturation = try
            _pure_saturation(T, pure)
        catch err
            err isa NumericalFailure || rethrow()
            nothing
        end
        if saturation === nothing
            pure_scale = R * T / _density_coefficient(T, [1.0], pure)
            log_volatility[i] = log(pure_scale) -
                                2.0 * model.m[i] * model.epsilon[i] / T
        else
            log_volatility[i] = log(saturation.P)
        end
    end

    maximum_log = maximum(log_volatility)
    weights = x .* exp.(log_volatility .- maximum_log)
    weight_sum = sum(weights)
    base_pressure = if weight_sum > 0.0 &&
                       -690.0 < maximum_log < 690.0
        exp(maximum_log) * weight_sum
    else
        0.01 * pressure_scale
    end
    if !isfinite(base_pressure) || base_pressure <= 0.0
        base_pressure = 0.01 * pressure_scale
    end

    pressure_seeds = vcat(
        base_pressure .* [1.0, 0.5, 2.0, 0.2, 5.0, 0.05, 10.0],
        pressure_scale .* exp.(
            collect(range(log(1.0e-10), log(0.25); length=18))
        )
    )
    filter!(p -> isfinite(p) && p > 0.0, pressure_seeds)
    unique!(pressure_seeds)

    composition_logit = log(x[1]) - log(x[2])
    volatility_logit = composition_logit +
                       log_volatility[1] - log_volatility[2]
    logit_seeds = Float64[
        clamp(volatility_logit, -650.0, 650.0),
        clamp(composition_logit, -650.0, 650.0)
    ]
    for fraction in (0.001, 0.01, 0.05, 0.2, 0.5, 0.8, 0.95, 0.99, 0.999)
        push!(logit_seeds, log(fraction) - log1p(-fraction))
    end
    unique!(logit_seeds)

    vapor_seeds = Tuple{Float64,Isotherm}[]
    for logit in logit_seeds
        y = _fraction_pair(logit)
        all(v -> v > 0.0, y) || continue
        try
            push!(vapor_seeds, (logit, _isotherm(T, y, model)))
        catch err
            err isa NumericalFailure || rethrow()
        end
    end

    for pressure in pressure_seeds
        liquid_roots = _density_roots(liquid_iso, pressure)
        isempty(liquid_roots) && continue
        rhoL = liquid_roots[end]
        for (logit, vapor_iso) in vapor_seeds
            vapor_roots = _density_roots(vapor_iso, pressure)
            isempty(vapor_roots) && continue
            rhoV = vapor_roots[1]
            rhoL > rhoV * (1.0 + 1.0e-6) || continue
            initial = [log(rhoL), log(rhoV), logit]
            solution = _bubble_newton(
                initial, T, x, model, liquid_iso.coefficient
            )
            solution === nothing && continue
            certified = _certify_bubble(solution, liquid_iso)
            certified === nothing || return certified
        end
    end
    return _bubble_failure(
        2, "no distinct, mechanically stable bubble equilibrium converged"
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _scalar(T_K, "T_K")
    model = _parameters(
        m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol
    )
    xx = _composition(x_liquid, length(model.m))
    try
        if length(xx) == 1 || any(v -> v == 0.0, xx)
            active = argmax(xx)
            pure = _single_component(model, active)
            saturation = _pure_saturation(T, pure)
            saturation === nothing && return _bubble_failure(
                length(xx), "no pure-component saturation equilibrium converged"
            )
            y = zeros(length(xx))
            y[active] = 1.0
            return (
                P_Pa=saturation.P,
                y_vapor=y,
                rho_liquid_mol_m3=saturation.rhoL,
                rho_vapor_mol_m3=saturation.rhoV,
                converged=true,
                status="ok"
            )
        end
        return _binary_bubble(T, xx, model)
    catch err
        err isa NumericalFailure || rethrow()
        return _bubble_failure(length(xx), sprint(showerror, err))
    end
end

end