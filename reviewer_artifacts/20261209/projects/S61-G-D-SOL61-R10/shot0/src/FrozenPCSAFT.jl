module FrozenPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_LIMIT = Float64(pi) / (3.0 * sqrt(2.0))
const ETA_TOP = ETA_LIMIT * (1.0 - 2.0e-12)
const PRESSURE_RTOL = 5.0e-10
const BUBBLE_TOL = 2.0e-8

# Rows correspond to powers eta^0 through eta^6. The precision and
# multipliers are those in the supplied PERTPAR routine.
const A_COEFF = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

const B_COEFF = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (1.11913959304690 * 2.0, 0.34975477607218 * 2.0,
        -0.12787874908050 * 2.0),
    (-1.33419498282114 * 3.0, 1.29752244631769 * 3.0,
        -3.05195205099107 * 3.0),
    (-5.25089420371162 * 4.0, -4.30386791194303 * 4.0,
        5.16051899359931 * 4.0),
    (5.37112827253230 * 5.0, 38.5344528930499 * 5.0,
        -7.76088601041257 * 5.0),
    (34.4252230677698 * 6.0, -26.9710769414608 * 6.0,
        15.6044623461691 * 6.0),
    (-50.8003365888685 * 7.0, -23.6010990650801 * 7.0,
        -4.23812936930675 * 7.0),
)

# First derivatives in all seeded variables, and a second derivative
# in variable 1 (number density). Tuples avoid heap-allocated gradients
# during the repeated one-variable pressure evaluations.
struct _Jet{N}
    value::Float64
    gradient::NTuple{N,Float64}
    density_second::Float64
end

function _constant(value::Real, ::Val{N}) where {N}
    return _Jet{N}(Float64(value), ntuple(i -> 0.0, Val(N)), 0.0)
end

function _seed(value::Real, index::Int, ::Val{N}) where {N}
    return _Jet{N}(Float64(value),
        ntuple(i -> i == index ? 1.0 : 0.0, Val(N)), 0.0)
end

Base.zero(a::_Jet{N}) where {N} = _constant(0.0, Val(N))
Base.one(a::_Jet{N}) where {N} = _constant(1.0, Val(N))

function Base.:+(a::_Jet{N}, b::_Jet{N}) where {N}
    return _Jet{N}(a.value + b.value,
        ntuple(i -> a.gradient[i] + b.gradient[i], Val(N)),
        a.density_second + b.density_second)
end

function Base.:+(a::_Jet{N}, b::Real) where {N}
    return _Jet{N}(a.value + Float64(b), a.gradient, a.density_second)
end

Base.:+(a::Real, b::_Jet) = b + a

function Base.:-(a::_Jet{N}) where {N}
    return _Jet{N}(-a.value,
        ntuple(i -> -a.gradient[i], Val(N)), -a.density_second)
end

Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::_Jet) = (-b) + a

function Base.:*(a::_Jet{N}, b::_Jet{N}) where {N}
    return _Jet{N}(a.value * b.value,
        ntuple(i -> a.gradient[i] * b.value +
            a.value * b.gradient[i], Val(N)),
        a.density_second * b.value +
            2.0 * a.gradient[1] * b.gradient[1] +
            a.value * b.density_second)
end

function Base.:*(a::_Jet{N}, b::Real) where {N}
    value = Float64(b)
    return _Jet{N}(a.value * value,
        ntuple(i -> a.gradient[i] * value, Val(N)),
        a.density_second * value)
end

Base.:*(a::Real, b::_Jet) = b * a

function _unary(a::_Jet{N}, value::Float64,
        first::Float64, second::Float64) where {N}
    return _Jet{N}(value,
        ntuple(i -> first * a.gradient[i], Val(N)),
        first * a.density_second + second * a.gradient[1]^2)
end

function Base.inv(a::_Jet)
    reciprocal = 1.0 / a.value
    return _unary(a, reciprocal, -reciprocal^2, 2.0 * reciprocal^3)
end

Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * (1.0 / Float64(b))
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet, power::Integer)
    if power == 0
        return one(a)
    elseif power == 1
        return a
    elseif power < 0
        return inv(a^(-power))
    end
    value = a.value^power
    first = Float64(power) * a.value^(power - 1)
    second = Float64(power * (power - 1)) * a.value^(power - 2)
    return _unary(a, value, first, second)
end

function Base.exp(a::_Jet)
    value = exp(a.value)
    return _unary(a, value, value, value)
end

function Base.log(a::_Jet)
    reciprocal = 1.0 / a.value
    return _unary(a, log(a.value), reciprocal, -reciprocal^2)
end

function Base.log1p(a::_Jet)
    reciprocal = 1.0 / (1.0 + a.value)
    return _unary(a, log1p(a.value), reciprocal, -reciprocal^2)
end

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    sigma_cubed::Matrix{Float64}
    energy::Matrix{Float64}
end

function _vector(input, name::AbstractString)
    input isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(value -> value isa Real, input) ||
        throw(ArgumentError("$name must contain real numbers"))
    values = Float64.(collect(input))
    all(isfinite, values) ||
        throw(ArgumentError("$name must contain finite Float64 values"))
    return values
end

function _positive(input, name::AbstractString)
    input isa Real || throw(ArgumentError("$name must be real"))
    value = Float64(input)
    isfinite(value) && value > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return value
end

function _nonnegative(input, name::AbstractString)
    input isa Real || throw(ArgumentError("$name must be real"))
    value = Float64(input)
    isfinite(value) && value >= 0.0 ||
        throw(ArgumentError("$name must be finite and nonnegative"))
    return value
end

function _model(m, sigma, epsilon, kij, mass=nothing)
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(mv)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(sv) == n && length(ev) == n ||
        throw(ArgumentError("component parameter vectors must have equal lengths"))
    all(value -> value > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(value -> value > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(value -> value >= 0.0, ev) ||
        throw(ArgumentError("energy parameters must be nonnegative"))

    masses = mass === nothing ? ones(n) : _vector(mass, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar mass vector has the wrong length"))
    all(value -> value > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ncomp by ncomp"))
    all(value -> value isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kv = Float64.(kij)
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in 1:n
            isapprox(kv[i, j], kv[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    sig3 = zeros(n, n)
    energies = zeros(n, n)
    for i in 1:n, j in 1:n
        correction = i == j ? 0.0 : 0.5 * kv[i, j] + 0.5 * kv[j, i]
        diameter = 0.5 * sv[i] + 0.5 * sv[j]
        sig3[i, j] = diameter^3
        energies[i, j] = (1.0 - correction) * sqrt(ev[i]) * sqrt(ev[j])
    end
    all(isfinite, sig3) && all(isfinite, energies) ||
        throw(ArgumentError("mixed parameters exceed the Float64 numerical range"))
    return _Model(mv, sv, ev, masses, sig3, energies)
end

function _composition(input, n::Int)
    x = _vector(input, "composition")
    length(x) == n ||
        throw(ArgumentError("composition has the wrong length"))
    all(value -> value >= 0.0, x) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(x)
    isfinite(total) && total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return x ./ total
end

function _phase_name(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    name = lowercase(strip(phase))
    name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return Symbol(name)
end

# This function deliberately does not normalize x. Composition
# derivatives must treat each mole fraction as an independent variable.
function _prepare(model::_Model, T, x)
    n = length(model.m)
    d = ntuple(i -> model.sigma[i] *
        (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)), n)

    mean_m = zero(x[1])
    for i in 1:n
        mean_m = mean_m + x[i] * model.m[i]
    end

    moments = ntuple(k -> begin
        value = zero(x[1] * d[1])
        for i in 1:n
            value = value + x[i] * model.m[i] * d[i]^(k - 1)
        end
        (Float64(pi) / 6.0) * value
    end, 4)

    f1 = 1.0 - 1.0 / mean_m
    f2 = f1 * (1.0 - 2.0 / mean_m)
    ac = ntuple(k -> A_COEFF[k][1] + f1 * A_COEFF[k][2] +
        f2 * A_COEFF[k][3], 7)
    bc = ntuple(k -> B_COEFF[k][1] + f1 * B_COEFF[k][2] +
        f2 * B_COEFF[k][3], 7)

    order1 = zero(mean_m)
    order2 = zero(mean_m)
    for i in 1:n, j in 1:n
        weight = x[i] * x[j] * model.m[i] * model.m[j] *
            model.sigma_cubed[i, j]
        reduced_energy = model.energy[i, j] / T
        order1 = order1 + weight * reduced_energy
        order2 = order2 + weight * reduced_energy^2
    end

    return (T=T, x=x, m=model.m, d=d, moments=moments,
        mean_m=mean_m, ac=ac, bc=bc, order1=order1, order2=order2)
end

# Reduced residual Helmholtz energy a = Ares/(N k T) = Ares_molar/(R T).
# rho is the number density of molecules in angstrom^-3.
function _helmholtz(context, rho)
    b0, b1, b2, b3 = context.moments
    eta = rho * b3
    u = 1.0 - eta

    # Algebraic BMCSL form with finite coefficients at rho = 0.
    h1 = 3.0 * b1 * b2 / (b0 * b3)
    h2 = b2^3 / (b0 * b3^2)
    a_hs = h1 * eta / u + h2 * eta / u^2 +
        (h2 - 1.0) * log1p(-eta)
    a_hc = context.mean_m * a_hs
    zeta2 = rho * b2
    for i in eachindex(context.m)
        q = 0.5 * context.d[i]
        g_minus_one = eta / u + 3.0 * q * zeta2 / u^2 +
            2.0 * (q * zeta2)^2 / u^3
        a_hc = a_hc + context.x[i] * (1.0 - context.m[i]) *
            log1p(g_minus_one)
    end

    I1 = context.ac[7]
    I2 = context.bc[7]
    for k in 6:-1:1
        I1 = I1 * eta + context.ac[k]
        I2 = I2 * eta + context.bc[k]
    end

    # The reciprocal corrects the documented misprint in equation A.11.
    denominator = 1.0 +
        context.mean_m * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - context.mean_m) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    C1 = 1.0 / denominator

    a_disp = -2.0 * Float64(pi) * rho * I1 * context.order1 -
        Float64(pi) * rho * context.mean_m * C1 * I2 * context.order2
    return a_hc + a_disp
end

function _density_eos(context, eta::Float64)
    b3 = context.moments[4]
    rho = eta / b3
    a = _helmholtz(context, _seed(rho, 1, Val(1)))
    Z = 1.0 + rho * a.gradient[1]
    scale = R * context.T / (NUMBER_DENSITY_FACTOR * b3)
    pressure = scale * eta * Z
    slope = scale * (1.0 + 2.0 * rho * a.gradient[1] +
        rho^2 * a.density_second)
    return (P=pressure, Z=Z, a=a.value, slope=slope)
end

_finite_eos(e) = isfinite(e.P) && isfinite(e.Z) &&
    isfinite(e.a) && isfinite(e.slope)

function _sorted_unique(values; atol=1.0e-14, rtol=1.0e-10)
    ordered = sort!(collect(values))
    result = Float64[]
    for value in ordered
        if isempty(result) ||
                abs(value - result[end]) > atol +
                    rtol * max(abs(value), abs(result[end]))
            push!(result, value)
        end
    end
    return result
end

function _minimum_slope(context, lo, hi)
    golden = (sqrt(5.0) - 1.0) / 2.0
    left = hi - golden * (hi - lo)
    right = lo + golden * (hi - lo)
    fl = _density_eos(context, left).slope
    fr = _density_eos(context, right).slope
    for iteration in 1:48
        isfinite(fl) && isfinite(fr) || return nothing
        if fl < fr
            hi = right
            right = left
            fr = fl
            left = hi - golden * (hi - lo)
            fl = _density_eos(context, left).slope
        else
            lo = left
            left = right
            fl = fr
            right = lo + golden * (hi - lo)
            fr = _density_eos(context, right).slope
        end
    end
    eta = 0.5 * (lo + hi)
    e = _density_eos(context, eta)
    return _finite_eos(e) ? eta : nothing
end

function _slope_root(context, lo, hi)
    flo = _density_eos(context, lo).slope
    for iteration in 1:72
        mid = 0.5 * (lo + hi)
        (mid == lo || mid == hi) && return mid
        fm = _density_eos(context, mid).slope
        isfinite(fm) || return nothing
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

# Spinodal boundaries split the isotherm into monotonic pressure
# intervals. Local minimization of sampled pressure slopes also detects
# narrow negative-slope intervals near a critical point.
function _density_bounds(context)
    grid = Float64[0.0]
    append!(grid, exp.(range(log(1.0e-14), log(0.01); length=112)))
    append!(grid, range(0.01, ETA_TOP; length=481))
    grid = _sorted_unique(grid)
    slopes = Float64[]
    for eta in grid
        e = _density_eos(context, eta)
        _finite_eos(e) || return nothing
        push!(slopes, e.slope)
    end

    extra = Float64[]
    for k in 2:(length(grid) - 1)
        if slopes[k] <= slopes[k - 1] && slopes[k] <= slopes[k + 1] &&
                (slopes[k] < slopes[k - 1] || slopes[k] < slopes[k + 1])
            candidate = _minimum_slope(context, grid[k - 1], grid[k + 1])
            if candidate !== nothing
                e = _density_eos(context, candidate)
                e.slope <= 0.0 && push!(extra, candidate)
            end
        end
    end
    append!(grid, extra)
    grid = _sorted_unique(grid)
    spinodals = Float64[]
    previous_eta = grid[1]
    previous_slope = _density_eos(context, previous_eta).slope
    for k in 2:length(grid)
        eta = grid[k]
        slope = _density_eos(context, eta).slope
        isfinite(slope) || return nothing
        if previous_slope == 0.0 && previous_eta > 0.0
            push!(spinodals, previous_eta)
        elseif slope != 0.0 &&
                signbit(previous_slope) != signbit(slope)
            root = _slope_root(context, previous_eta, eta)
            root === nothing && return nothing
            push!(spinodals, root)
        end
        if slope == 0.0 && eta < ETA_TOP
            push!(spinodals, eta)
        end
        previous_eta = eta
        previous_slope = slope
    end
    spinodals = _sorted_unique(spinodals)
    return vcat(0.0, spinodals, ETA_TOP)
end

function _pressure_root(context, pressure, lower, upper)
    elo = _density_eos(context, lower)
    ehi = _density_eos(context, upper)
    _finite_eos(elo) && _finite_eos(ehi) || return nothing
    flo = elo.P - pressure
    fhi = ehi.P - pressure
    tolerance = PRESSURE_RTOL * pressure
    lower > 0.0 && abs(flo) <= tolerance && return lower
    abs(fhi) <= tolerance && return upper
    signbit(flo) != signbit(fhi) || return nothing

    ideal_eta = pressure * NUMBER_DENSITY_FACTOR *
        context.moments[4] / (R * context.T)
    eta = isfinite(ideal_eta) && lower < ideal_eta < upper ?
        ideal_eta : 0.5 * (lower + upper)
    best_eta = eta
    best_error = Inf

    for iteration in 1:180
        e = _density_eos(context, eta)
        _finite_eos(e) || return nothing
        residual = e.P - pressure
        if abs(residual) < best_error
            best_error = abs(residual)
            best_eta = eta
        end
        abs(residual) <= tolerance && return eta

        if signbit(residual) == signbit(flo)
            lower = eta
            flo = residual
        else
            upper = eta
            fhi = residual
        end

        proposal = e.slope == 0.0 ? NaN : eta - residual / e.slope
        if !isfinite(proposal) || !(lower < proposal < upper) ||
                proposal == eta
            proposal = 0.5 * (lower + upper)
        end
        (proposal == lower || proposal == upper) && break
        eta = proposal
    end
    return best_error <= tolerance ? best_eta : nothing
end

function _pressure_roots(context, pressure, bounds)
    roots = Float64[]
    for k in 1:(length(bounds) - 1)
        root = _pressure_root(context, pressure, bounds[k], bounds[k + 1])
        if root !== nothing && root > 0.0 && root <= ETA_TOP
            e = _density_eos(context, root)
            if _finite_eos(e) && e.Z > 0.0 && e.P > 0.0 && e.slope >= 0.0
                push!(roots, root)
            end
        end
    end
    return _sorted_unique(roots; atol=1.0e-16, rtol=1.0e-9)
end

function _select_root(context, roots, phase::Symbol)
    phase == :vapor && return first(roots)
    phase == :liquid && return last(roots)
    best = first(roots)
    best_g = Inf
    for eta in roots
        e = _density_eos(context, eta)
        g = e.a + e.Z - 1.0 - log(e.Z)
        if g < best_g
            best_g = g
            best = eta
        end
    end
    return best
end

function _derivative_context(model, T, x)
    n = length(x)
    dimension = Val(n + 2)
    Tj = _seed(T, 2, dimension)
    xj = ntuple(i -> _seed(x[i], i + 2, dimension), n)
    return _prepare(model, Tj, xj)
end

function _state_failure(n::Int, message::AbstractString)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, P_Pa=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_P_J_mol_K=NaN, Sres_rho_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), packing_fraction=NaN,
        converged=false, message=String(message))
end

function _thermodynamics(model, T, x, eta, context,
        derivative_context=nothing)
    n = length(x)
    rho = eta / context.moments[4]
    dc = derivative_context === nothing ?
        _derivative_context(model, T, x) : derivative_context
    a = _helmholtz(dc, _seed(rho, 1, Val(n + 2)))
    all(isfinite, a.gradient) && isfinite(a.value) ||
        return _state_failure(n, "nonfinite Helmholtz derivatives")
    Z = 1.0 + rho * a.gradient[1]
    Z > 0.0 && isfinite(Z) ||
        return _state_failure(n, "nonpositive compressibility factor")

    rho_molar = rho / NUMBER_DENSITY_FACTOR
    pressure = R * T * rho_molar * Z
    A = R * T * a.value
    H = R * T * (-T * a.gradient[2] + Z - 1.0)
    S_volume = R * (-T * a.gradient[2] - a.value)
    S_pressure = S_volume + R * log(Z)
    G = R * T * (a.value + Z - 1.0 - log(Z))
    mean_derivative = 0.0
    mean_mass = 0.0
    for i in 1:n
        mean_derivative += x[i] * a.gradient[i + 2]
        mean_mass += x[i] * model.mass[i]
    end
    lnphi = [a.value + Z - 1.0 + a.gradient[i + 2] -
        mean_derivative - log(Z) for i in 1:n]
    mass_density = rho_molar * mean_mass * 1.0e-3
    all(isfinite, (rho_molar, pressure, A, H, S_volume, S_pressure,
        G, mass_density)) && all(isfinite, lnphi) ||
        return _state_failure(n, "nonfinite thermodynamic properties")

    # Required entropy follows the public reference table's fixed-volume
    # convention. The pressure-reference entropy from A.48 is also exposed.
    return (rho_mol_m3=rho_molar, rho_mass_kg_m3=mass_density,
        P_Pa=pressure, Z=Z, Ares_J_mol=A, Hres_J_mol=H,
        Sres_J_mol_K=S_volume, Sres_P_J_mol_K=S_pressure,
        Sres_rho_J_mol_K=S_volume, Gres_J_mol=G,
        lnphi=lnphi, packing_fraction=eta, converged=true, message="ok")
end

function _solve_state(model, T, pressure, x, context, bounds,
        phase::Symbol, derivative_context=nothing)
    bounds === nothing &&
        return _state_failure(length(x), "nonfinite pressure isotherm")
    roots = _pressure_roots(context, pressure, bounds)
    isempty(roots) &&
        return _state_failure(length(x),
            "no converged mechanically stable density root in the physical domain")
    eta = _select_root(context, roots, phase)
    result = _thermodynamics(model, T, x, eta, context, derivative_context)
    if result.converged &&
            abs(result.P_Pa - pressure) > 5.0e-8 * pressure
        return _state_failure(length(x), "density root failed pressure recovery")
    end
    return result
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous fixed-density PC-SAFT state. Density is in mol/m^3.
Return P_Pa, total Z, Ares_J_mol, and converged. Zero density is supported.
The fixed-density curve may include mechanically unstable states.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    density = _nonnegative(rho_mol_m3, "molar density")
    model = _model(m, sigma_A, epsilon_K, kij)
    composition = _composition(x, length(model.m))
    context = _prepare(model, T, composition)
    eta = density * NUMBER_DENSITY_FACTOR * context.moments[4]
    isfinite(eta) && eta < ETA_LIMIT ||
        throw(DomainError(density, "density exceeds the physical packing domain"))
    e = _density_eos(context, eta)
    if !_finite_eos(e)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false,
            message="nonfinite fixed-density EOS evaluation")
    end
    return (P_Pa=e.P, Z=e.Z, Ares_J_mol=R * T * e.a,
        converged=true, message="ok")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state using phase "stable", "vapor", or "liquid".
Stable selects the lowest Gibbs energy among mechanically stable density
roots at the supplied composition. It does not perform a composition flash.
Sres_J_mol_K uses the public table's volume reference; Sres_P_J_mol_K
uses the pressure reference of Appendix A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    pressure = _positive(P_Pa, "pressure")
    model = _model(m, sigma_A, epsilon_K, kij, molar_mass_g_mol)
    composition = _composition(x, length(model.m))
    selected_phase = _phase_name(phase)
    context = _prepare(model, T, composition)
    bounds = _density_bounds(context)
    return _solve_state(model, T, pressure, composition,
        context, bounds, selected_phase)
end

function _bubble_failure(message::AbstractString)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=String(message))
end

function _bubble_result(data, residual)
    return (P_Pa=data.P, y_vapor=copy(data.y),
        rho_liquid_mol_m3=data.liquid.rho_mol_m3,
        rho_vapor_mol_m3=data.vapor.rho_mol_m3,
        lnphi_liquid=copy(data.liquid.lnphi),
        lnphi_vapor=copy(data.vapor.lnphi),
        fugacity_residual=residual, converged=true, message="ok")
end

function _logaddexp(a, b)
    largest = max(a, b)
    return largest + log1p(exp(min(a, b) - largest))
end

# Return both fractions and their logarithms. Computing the minority
# fraction directly avoids subtraction cancellation near an endpoint.
function _logistic_pair(v)
    if v >= 0.0
        ratio = exp(-v)
        denominator = 1.0 + ratio
        logden = log1p(ratio)
        return [1.0 / denominator, ratio / denominator],
            (-logden, -v - logden)
    else
        ratio = exp(v)
        denominator = 1.0 + ratio
        logden = log1p(ratio)
        return [ratio / denominator, 1.0 / denominator],
            (v - logden, -logden)
    end
end

function _pressure_samples(context, bounds, span; count=48)
    logscale = log(R) + log(context.T) -
        log(NUMBER_DENSITY_FACTOR) - log(context.moments[4])
    top = _density_eos(context, ETA_TOP).P
    hi = isfinite(top) && top > 0.0 ? log(top) :
        logscale + log(max(10.0, 100.0 * context.mean_m))
    hi = min(690.0, hi)
    lo = max(-690.0, logscale - span)
    lo < hi || return Float64[]
    samples = collect(range(lo, hi; length=count))

    for eta in bounds
        p = _density_eos(context, eta).P
        if isfinite(p) && p > 0.0
            q = log(p)
            for offset in (-2.0, -0.7, -0.1, -1.0e-7, 1.0e-7, 0.1)
                value = q + offset
                lo <= value <= hi && push!(samples, value)
            end
        end
    end
    for eta in (0.03, 0.07, 0.12, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7)
        p = _density_eos(context, eta).P
        if isfinite(p) && p > 0.0
            q = log(p)
            lo <= q <= hi && push!(samples, q)
        end
    end
    return _sorted_unique(samples; atol=1.0e-11, rtol=0.0)
end

function _pure_bubble_value(model, T, x, active, q, context, bounds, dc)
    isfinite(q) && -700.0 < q < 700.0 || return nothing
    pressure = exp(q)
    roots = _pressure_roots(context, pressure, bounds)
    length(roots) >= 2 || return nothing
    ev = first(roots)
    el = last(roots)
    el > ev * (1.0 + 1.0e-7) || return nothing
    liquid = _thermodynamics(model, T, x, el, context, dc)
    vapor = _thermodynamics(model, T, x, ev, context, dc)
    liquid.converged && vapor.converged || return nothing
    residual = liquid.lnphi[active] - vapor.lnphi[active]
    isfinite(residual) || return nothing
    return (P=pressure, y=x, liquid=liquid, vapor=vapor, residual=residual)
end

function _pure_bubble(model, T, x, context, bounds, dc)
    active = findfirst(value -> value > 0.0, x)
    span = min(650.0,
        max(40.0, 8.0 * model.m[active] * model.epsilon[active] / T))
    samples = _pressure_samples(context, bounds, span; count=80)
    previous_q = NaN
    previous = nothing
    for q in samples
        data = _pure_bubble_value(model, T, x, active, q, context, bounds, dc)
        data === nothing && continue
        abs(data.residual) <= BUBBLE_TOL &&
            return _bubble_result(data, abs(data.residual))
        if previous !== nothing &&
                signbit(previous.residual) != signbit(data.residual)
            lo = previous_q
            hi = q
            flo = previous.residual
            fhi = data.residual
            for iteration in 1:100
                proposal = (lo * fhi - hi * flo) / (fhi - flo)
                width = hi - lo
                if !isfinite(proposal) ||
                        !(lo + 0.1 * width < proposal < hi - 0.1 * width)
                    proposal = 0.5 * (lo + hi)
                end
                mid = _pure_bubble_value(model, T, x, active,
                    proposal, context, bounds, dc)
                mid === nothing && break
                abs(mid.residual) <= BUBBLE_TOL &&
                    return _bubble_result(mid, abs(mid.residual))
                if signbit(mid.residual) == signbit(flo)
                    lo = proposal
                    flo = mid.residual
                else
                    hi = proposal
                    fhi = mid.residual
                end
            end
        end
        previous_q = q
        previous = data
    end
    return _bubble_failure("no resolved pure-component saturation point")
end

function _binary_residual(model, T, x, logx, q, v, liquid_context,
        liquid_bounds, liquid_dc)
    isfinite(q) && isfinite(v) &&
        -700.0 < q < 700.0 && -700.0 < v < 700.0 || return nothing
    pressure = exp(q)
    y, logy = _logistic_pair(v)
    liquid = _solve_state(model, T, pressure, x, liquid_context,
        liquid_bounds, :liquid, liquid_dc)
    liquid.converged || return nothing
    vapor_context = _prepare(model, T, y)
    vapor_bounds = _density_bounds(vapor_context)
    vapor_bounds === nothing && return nothing
    vapor = _solve_state(model, T, pressure, y, vapor_context,
        vapor_bounds, :vapor)
    vapor.converged || return nothing

    # Packing fractions, rather than molar-density ordering, distinguish
    # the phases for mixtures with very different chain lengths.
    liquid.packing_fraction >
        vapor.packing_fraction * (1.0 + 1.0e-7) || return nothing
    residual = (
        logx[1] + liquid.lnphi[1] - logy[1] - vapor.lnphi[1],
        logx[2] + liquid.lnphi[2] - logy[2] - vapor.lnphi[2],
    )
    all(isfinite, residual) || return nothing
    return (P=pressure, y=y, liquid=liquid, vapor=vapor, residual=residual)
end

_residual_norm(data) = max(abs(data.residual[1]), abs(data.residual[2]))

function _jacobian_column(evaluator, q, v, variable, base)
    step = 1.0e-4
    for attempt in 1:5
        plus = variable == 1 ? evaluator(q + step, v) :
            evaluator(q, v + step)
        minus = variable == 1 ? evaluator(q - step, v) :
            evaluator(q, v - step)
        if plus !== nothing && minus !== nothing
            return ntuple(i -> (plus.residual[i] - minus.residual[i]) /
                (2.0 * step), 2)
        elseif plus !== nothing
            return ntuple(i -> (plus.residual[i] - base.residual[i]) /
                step, 2)
        elseif minus !== nothing
            return ntuple(i -> (base.residual[i] - minus.residual[i]) /
                step, 2)
        end
        step *= 0.25
    end
    return nothing
end

function _bubble_newton(evaluator, q, v)
    data = evaluator(q, v)
    data === nothing && return nothing
    for iteration in 1:60
        norm = _residual_norm(data)
        norm <= BUBBLE_TOL && return data
        first = _jacobian_column(evaluator, q, v, 1, data)
        second = _jacobian_column(evaluator, q, v, 2, data)
        (first === nothing || second === nothing) && return nothing
        j11, j21 = first
        j12, j22 = second
        determinant = j11 * j22 - j12 * j21
        jacobian_scale = max(abs(j11), abs(j12), abs(j21), abs(j22))
        isfinite(determinant) &&
            abs(determinant) > 1.0e-13 * max(1.0, jacobian_scale^2) ||
            return nothing
        r1, r2 = data.residual
        dq = (-r1 * j22 + j12 * r2) / determinant
        dv = (j21 * r1 - j11 * r2) / determinant
        isfinite(dq) && isfinite(dv) || return nothing
        limiter = max(1.0, abs(dq) / 2.0, abs(dv) / 5.0)
        dq /= limiter
        dv /= limiter

        accepted = false
        fraction = 1.0
        for trial in 1:18
            next_q = q + fraction * dq
            next_v = v + fraction * dv
            candidate = evaluator(next_q, next_v)
            if candidate !== nothing
                next_norm = _residual_norm(candidate)
                if next_norm < norm * (1.0 - 1.0e-4 * fraction) ||
                        next_norm <= BUBBLE_TOL
                    q = next_q
                    v = next_v
                    data = candidate
                    accepted = true
                    break
                end
            end
            fraction *= 0.5
        end
        accepted || return nothing
    end
    return _residual_norm(data) <= BUBBLE_TOL ? data : nothing
end

function _add_seed!(seeds, q, v)
    isfinite(q) && isfinite(v) || return
    -699.0 < q < 699.0 || return
    v = clamp(v, -699.0, 699.0)
    for seed in seeds
        abs(q - seed[1]) < 0.04 && abs(v - seed[2]) < 0.04 && return
    end
    push!(seeds, (q, v))
    return
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary VLE bubble point. x_liquid is a normalized
two-element vector; a scalar first-component fraction is also accepted.
Pure-composition endpoints use a saturation calculation. A failed or
unresolved calculation returns converged=false and NaN result fields.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    model = _model(m, sigma_A, epsilon_K, kij, molar_mass_g_mol)
    length(model.m) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    input = x_liquid isa Real ?
        [Float64(x_liquid), 1.0 - Float64(x_liquid)] : x_liquid
    x = _composition(input, 2)
    liquid_context = _prepare(model, T, x)
    liquid_bounds = _density_bounds(liquid_context)
    liquid_bounds === nothing &&
        return _bubble_failure("nonfinite liquid isotherm")
    liquid_dc = _derivative_context(model, T, x)
    if x[1] == 0.0 || x[2] == 0.0
        return _pure_bubble(model, T, x, liquid_context, liquid_bounds, liquid_dc)
    end

    logx = (log(x[1]), log(x[2]))
    evaluator = (q, v) -> _binary_residual(model, T, x, logx, q, v,
        liquid_context, liquid_bounds, liquid_dc)
    span = min(650.0,
        max(35.0, 6.0 * maximum(model.m .* model.epsilon) / T))
    samples = _pressure_samples(liquid_context, liquid_bounds, span; count=48)
    primary = Tuple{Float64,Float64}[]
    secondary = Tuple{Float64,Float64}[]
    for q in samples
        pressure = exp(q)
        liquid = _solve_state(model, T, pressure, x, liquid_context,
            liquid_bounds, :liquid, liquid_dc)
        liquid.converged || continue
        logw1 = logx[1] + liquid.lnphi[1]
        logw2 = logx[2] + liquid.lnphi[2]
        estimated_q = q + _logaddexp(logw1, logw2)
        estimated_v = logw1 - logw2
        _add_seed!(primary, estimated_q, estimated_v)
        _add_seed!(secondary, q, estimated_v)
    end

    for seed in primary
        result = _bubble_newton(evaluator, seed[1], seed[2])
        result !== nothing &&
            return _bubble_result(result, _residual_norm(result))
    end
    for seed in secondary
        result = _bubble_newton(evaluator, seed[1], seed[2])
        result !== nothing &&
            return _bubble_result(result, _residual_norm(result))
    end
    for seed in primary
        for offset in (-2.0, 2.0, -6.0, 6.0)
            result = _bubble_newton(evaluator, seed[1],
                clamp(seed[2] + offset, -699.0, 699.0))
            result !== nothing &&
                return _bubble_result(result, _residual_norm(result))
        end
    end
    return _bubble_failure("no distinct VLE solution converged from the pressure search")
end

end