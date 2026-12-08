module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const NUMBER_PER_MOLAR_A3 = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1.0 - 1.0e-10)

# Rows correspond to a0, a1, a2 and b0, b1, b2.
# Each row contains the coefficients for powers zero through six.
const COEFF_A = (
    (0.9105631445, 0.6361281449, 2.6861347891,
     -26.547362491, 97.759208784, -159.59154087, 91.297774084),
    (-0.3084016918, 0.1860531159, -2.5030047259,
     21.419793629, -65.255885330, 83.318680481, -33.746922930),
    (-0.0906148351, 0.4527842806, 0.5962700728,
     -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368)
)
const COEFF_B = (
    (0.7240946941, 2.2382791861, -4.0025849485,
     -21.003576815, 26.855641363, 206.55133841, -355.60235612),
    (-0.5755498075, 0.6995095521, 3.8925673390,
     -17.215471648, 192.67226447, -161.82646165, -165.20769346),
    (0.0976883116, -0.2557574982, -9.1558561530,
     20.642075974, -38.804430052, 93.626774077, -29.666905585)
)

# Small forward-mode differentiation implementation. Derivative vectors
# contain only the independent variables needed by the current calculation.
struct Dual <: Number
    value::Float64
    derivative::Vector{Float64}
end

function seed(value::Real, n::Int, index::Int)
    d = zeros(Float64, n)
    d[index] = 1.0
    return Dual(Float64(value), d)
end

Base.:+(a::Dual, b::Dual) =
    Dual(a.value + b.value, a.derivative + b.derivative)
Base.:+(a::Dual, b::Real) =
    Dual(a.value + Float64(b), a.derivative)
Base.:+(a::Real, b::Dual) = b + a

Base.:-(a::Dual) = Dual(-a.value, -a.derivative)
Base.:-(a::Dual, b::Dual) =
    Dual(a.value - b.value, a.derivative - b.derivative)
Base.:-(a::Dual, b::Real) =
    Dual(a.value - Float64(b), a.derivative)
Base.:-(a::Real, b::Dual) =
    Dual(Float64(a) - b.value, -b.derivative)

Base.:*(a::Dual, b::Dual) =
    Dual(a.value * b.value,
         b.value .* a.derivative + a.value .* b.derivative)
Base.:*(a::Dual, b::Real) =
    Dual(a.value * Float64(b), Float64(b) .* a.derivative)
Base.:*(a::Real, b::Dual) = b * a

function Base.:/(a::Dual, b::Dual)
    v = a.value / b.value
    return Dual(v, (a.derivative - v .* b.derivative) ./ b.value)
end
Base.:/(a::Dual, b::Real) =
    Dual(a.value / Float64(b), a.derivative ./ Float64(b))
Base.:/(a::Real, b::Dual) =
    Dual(Float64(a) / b.value,
         (-Float64(a) / b.value^2) .* b.derivative)

function Base.:^(a::Dual, n::Integer)
    if n == 0
        return Dual(1.0, zeros(Float64, length(a.derivative)))
    end
    return Dual(a.value^n,
                (n * a.value^(n - 1)) .* a.derivative)
end

Base.exp(a::Dual) = begin
    v = exp(a.value)
    Dual(v, v .* a.derivative)
end
Base.log(a::Dual) =
    Dual(log(a.value), a.derivative ./ a.value)
Base.log1p(a::Dual) =
    Dual(log1p(a.value), a.derivative ./ (1.0 + a.value))
Base.isfinite(a::Dual) =
    isfinite(a.value) && all(isfinite, a.derivative)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function positive_scalar(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return v
end

function real_vector(values, name)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    result = try
        Float64.(collect(values))
    catch
        throw(ArgumentError("$name must contain real numeric values"))
    end
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite values"))
    return result
end

function validate_parameters(T, x, m, sigma, epsilon, kij;
                             molar_mass=nothing)
    temperature = positive_scalar(T, "T_K")
    composition = real_vector(x, "x")
    n = length(composition)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))

    segments = real_vector(m, "m")
    diameters = real_vector(sigma, "sigma_A")
    energies = real_vector(epsilon, "epsilon_K")
    for (name, v) in (("m", segments), ("sigma_A", diameters),
                      ("epsilon_K", energies))
        length(v) == n ||
            throw(ArgumentError("$name must have the same length as x"))
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$name values must be strictly positive"))
    end

    all(t -> t >= 0.0, composition) ||
        throw(ArgumentError("composition values must be nonnegative"))
    total = sum(composition)
    isfinite(total) && total > 0.0 &&
        isapprox(total, 1.0; atol=1.0e-10, rtol=1.0e-10) ||
        throw(ArgumentError("composition must sum to one"))
    # Only remove roundoff in an already normalized external composition.
    composition ./= total

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    interactions = try
        Float64.(Matrix(kij))
    catch
        throw(ArgumentError("kij must contain real numeric values"))
    end
    all(isfinite, interactions) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(interactions[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        interactions[i, i] = 0.0
        for j in (i + 1):n
            isapprox(interactions[i, j], interactions[j, i];
                     atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * (interactions[i, j] + interactions[j, i])
            interactions[i, j] = v
            interactions[j, i] = v
        end
    end

    masses = nothing
    if molar_mass !== nothing
        masses = real_vector(molar_mass, "molar_mass_g_mol")
        length(masses) == n ||
            throw(ArgumentError("molar_mass_g_mol must have the same length as x"))
        all(t -> t > 0.0, masses) ||
            throw(ArgumentError("molar masses must be strictly positive"))
    end

    model = Parameters(segments, diameters, energies, interactions)
    return temperature, composition, model, masses
end

function validate_phase(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = String(phase)
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

error_message(err) = sprint(showerror, err)

pressure_failure(message) = (
    P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
    converged=false, message=String(message)
)

function state_failure(message, n)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN,
        Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
        lnphi=fill(NaN, n), converged=false,
        message=String(message)
    )
end

function bubble_failure(message, n; iterations=0)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, iterations=iterations,
        message=String(message)
    )
end

# Temperature/composition preparation is independent of density.
# This routine also accepts Dual temperature and composition variables.
function prepare(T, x, model::Parameters)
    n = length(x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
         for i in 1:n]

    c0 = 0.0
    c1 = 0.0
    c2 = 0.0
    c3 = 0.0
    for i in 1:n
        w = x[i] * model.m[i]
        c0 += w
        c1 += w * d[i]
        c2 += w * d[i]^2
        c3 += w * d[i]^3
    end

    f1 = (c0 - 1.0) / c0
    f2 = f1 * (c0 - 2.0) / c0
    a = [COEFF_A[1][i] + f1 * COEFF_A[2][i] +
         f2 * COEFF_A[3][i] for i in 1:7]
    b = [COEFF_B[1][i] + f1 * COEFF_B[2][i] +
         f2 * COEFF_B[3][i] for i in 1:7]

    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * (model.sigma[i] + model.sigma[j])
        eij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
              (1.0 - model.kij[i, j])
        eT = eij / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        s1 += w * eT
        s2 += w * eT^2
    end

    return (
        T=T, x=x, m=model.m, d=d, c0=c0, c3=c3,
        r1=c1 * c2 / (c0 * c3),
        r2=c2^3 / (c0 * c3^2),
        q2=c2 / c3,
        a=a, b=b, s1=s1, s2=s2,
        mol_per_eta=6.0 / (pi * c3 * NUMBER_PER_MOLAR_A3)
    )
end

function prepared_isfinite(p)
    return all(isfinite, (p.T, p.c0, p.c3, p.r1, p.r2,
                          p.q2, p.s1, p.s2, p.mol_per_eta)) &&
           all(isfinite, p.a) && all(isfinite, p.b) &&
           all(isfinite, p.d)
end

function polynomial_and_derivative(coefficients, eta)
    value = coefficients[end]
    derivative = 0.0
    for i in (length(coefficients) - 1):-1:1
        derivative = derivative * eta + value
        value = value * eta + coefficients[i]
    end
    return value, derivative
end

# Returns reduced residual Helmholtz energy and total compressibility.
# Moment ratios eliminate apparent zero-density singularities in A.6.
function thermo_eta(p, eta)
    q = 1.0 - eta
    zeta2 = eta * p.q2

    ahs = 3.0 * eta * p.r1 / q +
          eta * p.r2 / q^2 +
          (p.r2 - 1.0) * log1p(-eta)

    zhs = eta / q + 3.0 * eta * p.r1 / q^2 +
          eta^2 * (3.0 - eta) * p.r2 / q^3

    ahc = p.c0 * ahs
    zhc = p.c0 * zhs
    for i in eachindex(p.x)
        h = 0.5 * p.d[i]
        g = 1.0 / q + h * 3.0 * zeta2 / q^2 +
            h^2 * 2.0 * zeta2^2 / q^3
        rho_dg = eta / q^2 +
                 h * (3.0 * zeta2 / q^2 +
                      6.0 * zeta2 * eta / q^3) +
                 h^2 * (4.0 * zeta2^2 / q^3 +
                        6.0 * zeta2^2 * eta / q^4)
        weight = p.x[i] * (p.m[i] - 1.0)
        ahc -= weight * log(g)
        zhc -= weight * rho_dg / g
    end

    h1 = (8.0 * eta - 2.0 * eta^2) / q^4
    h2 = (20.0 * eta - 27.0 * eta^2 +
          12.0 * eta^3 - 2.0 * eta^4) /
         (q^2 * (2.0 - eta)^2)
    C1 = 1.0 / (1.0 + p.c0 * h1 + (1.0 - p.c0) * h2)
    C2 = -C1^2 * (
        p.c0 * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - p.c0) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (q^3 * (2.0 - eta)^3)
    )

    I1, I1_eta = polynomial_and_derivative(p.a, eta)
    I2, I2_eta = polynomial_and_derivative(p.b, eta)
    number_density = 6.0 * eta / (pi * p.c3)

    adisp = -2.0 * pi * number_density * I1 * p.s1 -
             pi * number_density * p.c0 * C1 * I2 * p.s2

    zdisp = -2.0 * pi * number_density *
            (I1 + eta * I1_eta) * p.s1 -
            pi * number_density * p.c0 *
            (C1 * (I2 + eta * I2_eta) + C2 * eta * I2) * p.s2

    return ahc + adisp, 1.0 + zhc + zdisp
end

function helmholtz(T, rho_mol, x, model)
    p = prepare(T, x, model)
    eta = rho_mol / p.mol_per_eta
    a, unused_Z = thermo_eta(p, eta)
    return a
end

function pressure_eta(p, eta)
    a, Z = thermo_eta(p, eta)
    return R * p.T * p.mol_per_eta * eta * Z
end

function pressure_and_slope(p, eta::Float64)
    e = seed(eta, 1, 1)
    a, Z = thermo_eta(p, e)
    P = R * p.T * p.mol_per_eta * e * Z
    return P.value, P.derivative[1]
end

# Composition derivatives here are unconstrained and at fixed molar
# (therefore molecular number) density. No normalization occurs internally.
function density_properties(T::Float64, rho::Float64, x, model;
                            thermal::Bool=true)
    n = length(x)
    ng = thermal ? n + 2 : n + 1
    rd = seed(rho, ng, 1)
    td = thermal ? seed(T, ng, 2) : T
    offset = thermal ? 2 : 1
    xd = [seed(x[i], ng, i + offset) for i in 1:n]
    a = helmholtz(td, rd, xd, model)
    isfinite(a) || throw(DomainError(rho, "nonfinite Helmholtz derivatives"))

    Z = 1.0 + rho * a.derivative[1]
    ax = [a.derivative[i + offset] for i in 1:n]
    projection = sum(x[i] * ax[i] for i in 1:n)
    mu = [a.value + Z - 1.0 + ax[i] - projection for i in 1:n]
    P = rho * R * T * Z
    all(isfinite, (a.value, Z, P)) && all(isfinite, mu) ||
        throw(DomainError(rho, "nonfinite thermodynamic result"))

    lnphi = Z > 0.0 ? mu .- log(Z) : fill(NaN, n)
    aT = thermal ? a.derivative[2] : NaN
    Hres = thermal ? R * T * (-T * aT + Z - 1.0) : NaN
    Srho = thermal ? R * (-T * aT - a.value) : NaN
    SPT = thermal && Z > 0.0 ? Srho + R * log(Z) : NaN

    return (
        rho=rho, P=P, Z=Z, a=a.value, mu=mu, lnphi=lnphi,
        Ares=R * T * a.value, Hres=Hres, Srho=Srho, SPT=SPT
    )
end

function bisect_zero(f, left::Float64, right::Float64;
                     atol::Float64=0.0, maxiter::Int=220)
    a = left
    b = right
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ErrorException("nonfinite bracketing residual"))
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ErrorException("root is not bracketed"))
    best = abs(fa) < abs(fb) ? a : b
    bestf = min(abs(fa), abs(fb))
    for iteration in 1:maxiter
        mid = a + 0.5 * (b - a)
        if mid == a || mid == b
            return best
        end
        fm = f(mid)
        isfinite(fm) ||
            throw(ErrorException("nonfinite root residual"))
        if abs(fm) < bestf
            best = mid
            bestf = abs(fm)
        end
        if abs(fm) <= atol
            return mid
        end
        if signbit(fa) != signbit(fm)
            b = mid
            fb = fm
        else
            a = mid
            fa = fm
        end
        if b - a <= 8.0 * eps(Float64) *
                    max(abs(a), abs(b), floatmin(Float64))
            return best
        end
    end
    return best
end

function golden_minimum(f, left::Float64, right::Float64)
    a = left
    b = right
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc = f(c)
    fd = f(d)
    for iteration in 1:65
        if fc < fd
            b = d
            d = c
            fd = fc
            c = b - ratio * (b - a)
            fc = f(c)
        else
            a = c
            c = d
            fc = fd
            d = a + ratio * (b - a)
            fd = f(d)
        end
    end
    return fc < fd ? c : d
end

# Locate spinodals, including negative slope pockets narrower than the
# initial grid, by refining sampled local minima of dP/deta.
function density_structure(p)
    grid = vcat(
        [0.0],
        10.0 .^ collect(range(-16.0, log10(0.02); length=100)),
        collect(range(0.02, ETA_LIMIT; length=500))
    )
    sort!(grid)
    unique!(grid)
    slopes = [pressure_and_slope(p, e)[2] for e in grid]
    all(isfinite, slopes) ||
        throw(ErrorException("nonfinite pressure slopes"))

    added = Float64[]
    slope_function = e -> pressure_and_slope(p, e)[2]
    for i in 2:(length(grid) - 1)
        if slopes[i] <= slopes[i - 1] && slopes[i] <= slopes[i + 1]
            emin = golden_minimum(slope_function, grid[i - 1], grid[i + 1])
            if slope_function(emin) < 0.0
                push!(added, emin)
            end
        end
    end
    if !isempty(added)
        append!(grid, added)
        sort!(grid)
        unique!(grid)
        slopes = [slope_function(e) for e in grid]
    end

    extrema = Float64[]
    for i in 1:(length(grid) - 1)
        da = slopes[i]
        db = slopes[i + 1]
        if da == 0.0 && grid[i] > 0.0
            push!(extrema, grid[i])
        elseif da != 0.0 && db != 0.0 && signbit(da) != signbit(db)
            push!(extrema, bisect_zero(slope_function, grid[i], grid[i + 1]))
        end
    end
    sort!(extrema)
    unique!(extrema)
    append!(grid, extrema)
    sort!(grid)
    unique!(grid)
    pressures = [pressure_eta(p, e) for e in grid]
    all(isfinite, pressures) ||
        throw(ErrorException("nonfinite pressure curve"))
    return (grid=grid, pressures=pressures, extrema=extrema)
end

function density_roots(p, target::Float64, structure)
    etas = Float64[]
    residuals = structure.pressures .- target
    f = e -> pressure_eta(p, e) - target

    # This supplies an accurate dilute root even when its packing fraction
    # is below the smallest positive scan point.
    ideal_eta = target / (R * p.T * p.mol_per_eta)
    if 0.0 < ideal_eta < ETA_LIMIT
        if abs(f(ideal_eta)) <= 1.0e-11 * target
            push!(etas, ideal_eta)
        end
    end

    for i in eachindex(structure.grid)
        if residuals[i] == 0.0 && structure.grid[i] > 0.0
            push!(etas, structure.grid[i])
        end
    end
    for i in 1:(length(structure.grid) - 1)
        fa = residuals[i]
        fb = residuals[i + 1]
        if fa != 0.0 && fb != 0.0 && signbit(fa) != signbit(fb)
            e = bisect_zero(f, structure.grid[i], structure.grid[i + 1];
                            atol=1.0e-12 * target)
            push!(etas, e)
        end
    end

    sort!(etas)
    distinct = Float64[]
    for e in etas
        if isempty(distinct) ||
           abs(e - distinct[end]) >
           1.0e-11 * max(abs(e), abs(distinct[end]), floatmin(Float64))
            push!(distinct, e)
        end
    end

    roots = NamedTuple[]
    for e in distinct
        0.0 < e < ETA_LIMIT || continue
        a, Z = thermo_eta(p, e)
        calculated, slope = pressure_and_slope(p, e)
        if !(isfinite(a) && isfinite(Z) && Z > 0.0 &&
             isfinite(slope) && slope > 0.0)
            continue
        end
        abs(calculated - target) <= max(1.0e-4, 1.0e-8 * target) ||
            continue
        rho = e * p.mol_per_eta
        gibbs = a + Z - 1.0 - log(Z)
        push!(roots, (
            eta=e, rho=rho, a=a, Z=Z, g=gibbs,
            P=calculated, slope=slope
        ))
    end
    return roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT equation at fixed molar density.
Returns pressure in Pa, total Z, residual Helmholtz energy in J/mol,
and a convergence flag. A direct calculation can represent a mechanically
unstable density; `converged` describes numerical success.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, model, masses = validate_parameters(
        T_K, x, m, sigma_A, epsilon_K, kij)
    rho = positive_scalar(rho_mol_m3, "rho_mol_m3")
    try
        p = prepare(T, xv, model)
        prepared_isfinite(p) ||
            return pressure_failure("nonfinite prepared parameters")
        eta = rho / p.mol_per_eta
        0.0 < eta < ETA_LIMIT ||
            return pressure_failure("density exceeds the admissible packing range")
        a, Z = thermo_eta(p, eta)
        P = rho * R * T * Z
        all(isfinite, (a, Z, P)) ||
            return pressure_failure("nonfinite fixed-density result")
        return (
            P_Pa=P, Z=Z, Ares_J_mol=R * T * a,
            eta=eta, converged=true, message="ok"
        )
    catch err
        err isa InterruptException && rethrow()
        return pressure_failure(error_message(err))
    end
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor and liquid select the lowest and highest mechanically stable
density roots. Stable selects the minimum homogeneous Gibbs energy.

`Sres_J_mol_K` uses the same-temperature, same-density ideal-gas reference
used by the supplied public table. `Sres_PT_J_mol_K` supplies the
same-temperature, same-pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, model, masses = validate_parameters(
        T_K, x, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol)
    P = positive_scalar(P_Pa, "P_Pa")
    requested_phase = validate_phase(phase)
    n = length(xv)
    try
        p = prepare(T, xv, model)
        prepared_isfinite(p) ||
            return state_failure("nonfinite prepared parameters", n)
        structure = density_structure(p)
        roots = density_roots(p, P, structure)
        isempty(roots) &&
            return state_failure("no admissible mechanically stable density root", n)

        index = if requested_phase == "vapor"
            1
        elseif requested_phase == "liquid"
            length(roots)
        else
            argmin([r.g for r in roots])
        end
        root = roots[index]
        properties = density_properties(T, root.rho, xv, model)
        properties.Z > 0.0 ||
            return state_failure("selected state has nonpositive Z", n)
        abs(properties.P - P) <= max(1.0e-4, 1.0e-7 * P) ||
            return state_failure("selected density fails the pressure residual check", n)
        all(isfinite, (properties.Hres, properties.Srho, properties.SPT)) ||
            return state_failure("nonfinite caloric properties", n)
        return (
            rho_mol_m3=root.rho,
            rho_mass_kg_m3=root.rho * sum(xv .* masses) * 1.0e-3,
            Z=properties.Z,
            Ares_J_mol=properties.Ares,
            Hres_J_mol=properties.Hres,
            Sres_J_mol_K=properties.Srho,
            Sres_PT_J_mol_K=properties.SPT,
            lnphi=properties.lnphi,
            P_Pa=properties.P,
            eta=root.eta,
            dP_drho_Pa_m3_mol=root.slope / p.mol_per_eta,
            density_root_count=length(roots),
            phase=requested_phase,
            converged=true,
            message="ok"
        )
    catch err
        err isa InterruptException && rethrow()
        return state_failure(error_message(err), n)
    end
end

function pure_parameters(model, index)
    return Parameters(
        [model.m[index]], [model.sigma[index]],
        [model.epsilon[index]], zeros(1, 1)
    )
end

# Pure-fluid saturation is a bracketed equality of liquid and vapor
# chemical potentials at common pressure.
function pure_saturation(T::Float64, model::Parameters)
    p = prepare(T, [1.0], model)
    prepared_isfinite(p) || return nothing
    structure = density_structure(p)
    length(structure.extrema) >= 2 || return nothing

    extreme_pressures = [pressure_eta(p, e) for e in structure.extrema]
    upper = maximum(extreme_pressures)
    isfinite(upper) && upper > 0.0 || return nothing
    lower_extreme = minimum(extreme_pressures)
    lower = max(upper * 1.0e-10,
                lower_extreme > 0.0 ?
                lower_extreme * (1.0 + 1.0e-9) : upper * 1.0e-10)
    upper *= 1.0 - 1.0e-9
    0.0 < lower < upper || return nothing

    function difference(P)
        roots = density_roots(p, P, structure)
        length(roots) >= 2 || return NaN
        return roots[end].g - roots[1].g
    end

    pressures = vcat(
        exp.(collect(range(log(lower), log(upper); length=75))),
        collect(range(lower, upper; length=35))
    )
    sort!(pressures)
    unique!(pressures)
    previous_P = NaN
    previous_f = NaN
    saturation_pressure = NaN
    for P in pressures
        f = difference(P)
        isfinite(f) || continue
        if abs(f) <= 1.0e-10
            saturation_pressure = P
            break
        elseif isfinite(previous_f) && signbit(f) != signbit(previous_f)
            saturation_pressure = bisect_zero(
                difference, previous_P, P; atol=1.0e-11)
            break
        end
        previous_P = P
        previous_f = f
    end
    isfinite(saturation_pressure) || return nothing
    roots = density_roots(p, saturation_pressure, structure)
    length(roots) >= 2 || return nothing
    L = roots[end]
    V = roots[1]
    abs(L.g - V.g) <= 2.0e-7 || return nothing
    L.rho > V.rho * (1.0 + 1.0e-6) || return nothing
    return (
        P=saturation_pressure, rhoL=L.rho, rhoV=V.rho,
        lnphiL=L.g, lnphiV=V.g
    )
end

# Compute both probabilities separately to preserve very small fractions.
function logistic_pair(z::Float64)
    if z >= 0.0
        e = exp(-z)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    end
    e = exp(z)
    return [e / (1.0 + e), 1.0 / (1.0 + e)]
end

function bubble_residual(u, T, x, model, liquid_preparation)
    all(isfinite, u) || return nothing
    abs(u[3]) < 700.0 || return nothing
    etaL = exp(u[1])
    etaV = exp(u[2])
    0.0 < etaL < ETA_LIMIT || return nothing
    0.0 < etaV < ETA_LIMIT || return nothing
    y = logistic_pair(u[3])
    all(v -> v > 0.0, y) || return nothing
    vapor_preparation = prepare(T, y, model)
    prepared_isfinite(vapor_preparation) || return nothing
    rhoL = etaL * liquid_preparation.mol_per_eta
    rhoV = etaV * vapor_preparation.mol_per_eta
    isfinite(rhoL) && isfinite(rhoV) &&
        rhoL > rhoV * (1.0 + 1.0e-6) || return nothing

    L = density_properties(T, rhoL, x, model; thermal=false)
    V = density_properties(T, rhoV, y, model; thermal=false)
    log_density_ratio = log(rhoL) - log(rhoV)
    f = [
        log_density_ratio + log(x[1]) - log(y[1]) + L.mu[1] - V.mu[1],
        log_density_ratio + log(x[2]) - log(y[2]) + L.mu[2] - V.mu[2],
        (L.P - V.P) / (R * T * (rhoL + rhoV))
    ]
    all(isfinite, f) || return nothing
    return (
        f=f, L=L, V=V, y=y, etaL=etaL, etaV=etaV,
        vapor_preparation=vapor_preparation
    )
end

function safe_bubble_residual(u, T, x, model, liquid_preparation)
    try
        return bubble_residual(u, T, x, model, liquid_preparation)
    catch err
        err isa InterruptException && rethrow()
        return nothing
    end
end

function bubble_newton(initial, T, x, model, liquid_preparation)
    u = copy(initial)
    current = safe_bubble_residual(u, T, x, model, liquid_preparation)
    current === nothing && return nothing
    for iteration in 1:100
        if maximum(abs.(current.f)) <= 2.0e-11
            return (point=current, iterations=iteration)
        end

        J = zeros(3, 3)
        usable = true
        for j in 1:3
            h = 1.0e-5 * max(1.0, abs(u[j]))
            plus = copy(u)
            minus = copy(u)
            plus[j] += h
            minus[j] -= h
            rp = safe_bubble_residual(plus, T, x, model, liquid_preparation)
            rm = safe_bubble_residual(minus, T, x, model, liquid_preparation)
            if rp !== nothing && rm !== nothing
                J[:, j] = (rp.f - rm.f) / (2.0 * h)
            elseif rp !== nothing
                J[:, j] = (rp.f - current.f) / h
            elseif rm !== nothing
                J[:, j] = (current.f - rm.f) / h
            else
                usable = false
                break
            end
        end
        usable && all(isfinite, J) || return nothing

        directions = Vector{Vector{Float64}}()
        delta = try
            -(J \ current.f)
        catch
            fill(NaN, 3)
        end
        all(isfinite, delta) && push!(directions, delta)
        # Regularized alternatives help at ill-conditioned initial guesses.
        JTJ = transpose(J) * J
        gradient = transpose(J) * current.f
        for regularization in (1.0e-6, 1.0e-3, 1.0e-1)
            d = try
                -((JTJ + regularization * Matrix{Float64}(I, 3, 3)) \ gradient)
            catch
                fill(NaN, 3)
            end
            all(isfinite, d) && push!(directions, d)
        end

        merit = sum(abs2, current.f)
        accepted = false
        for direction in directions
            maximum_step = maximum(abs.(direction))
            if maximum_step > 3.0
                direction = direction * (3.0 / maximum_step)
            end
            step = 1.0
            for backtrack in 1:20
                trial_u = u + step * direction
                trial = safe_bubble_residual(
                    trial_u, T, x, model, liquid_preparation)
                if trial !== nothing &&
                   sum(abs2, trial.f) < merit * (1.0 - 1.0e-4 * step)
                    u = trial_u
                    current = trial
                    accepted = true
                    break
                end
                step *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function verify_bubble(solution, T, x, model, pL, structureL)
    point = solution.point
    L = point.L
    V = point.V
    L.Z > 0.0 && V.Z > 0.0 || return nothing
    P = 0.5 * (L.P + V.P)
    isfinite(P) && P > 0.0 || return nothing
    pressure_error = abs(L.P - V.P) / max(P, 1.0)
    fugacity_error = maximum(abs.(
        log.(x) + L.lnphi - log.(point.y) - V.lnphi
    ))
    pressure_error <= 2.0e-7 && fugacity_error <= 2.0e-7 || return nothing

    pV = point.vapor_preparation
    slopeL = pressure_and_slope(pL, point.etaL)[2]
    slopeV = pressure_and_slope(pV, point.etaV)[2]
    isfinite(slopeL) && isfinite(slopeV) &&
        slopeL > 0.0 && slopeV > 0.0 || return nothing

    # Confirm the required liquid/vapor density branch at each composition.
    rootsL = density_roots(pL, P, structureL)
    structureV = density_structure(pV)
    rootsV = density_roots(pV, P, structureV)
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing
    abs(log(L.rho / rootsL[end].rho)) <= 2.0e-5 || return nothing
    abs(log(V.rho / rootsV[1].rho)) <= 2.0e-5 || return nothing
    L.rho > V.rho * (1.0 + 1.0e-6) || return nothing

    y = point.y / sum(point.y)
    return (
        P_Pa=P, y_vapor=y,
        rho_liquid_mol_m3=L.rho, rho_vapor_mol_m3=V.rho,
        lnphi_liquid=L.lnphi, lnphi_vapor=V.lnphi,
        pressure_relative_residual=pressure_error,
        fugacity_log_residual=fugacity_error,
        iterations=solution.iterations,
        converged=true, message="ok"
    )
end

function bubble_initial_guesses(T, x, model, pL, structureL)
    liquid_etas = Float64[]
    reference_pressure = max(1.0, R * T * pL.mol_per_eta * 1.0e-6)
    roots = density_roots(pL, reference_pressure, structureL)
    if !isempty(roots) && roots[end].eta > 0.08
        push!(liquid_etas, roots[end].eta)
    end
    for e in structureL.extrema
        e + 0.025 < ETA_LIMIT && push!(liquid_etas, e + 0.025)
    end
    append!(liquid_etas, [0.25, 0.35, 0.45, 0.55, 0.63])
    liquid_etas = unique(liquid_etas)

    guesses = Vector{Vector{Float64}}()
    for etaL in liquid_etas
        rhoL = etaL * pL.mol_per_eta
        L = try
            density_properties(T, rhoL, x, model; thermal=false)
        catch err
            err isa InterruptException && rethrow()
            nothing
        end
        L === nothing && continue
        l1 = log(x[1]) + L.mu[1]
        l2 = log(x[2]) + L.mu[2]
        all(isfinite, (l1, l2)) || continue
        z = clamp(l1 - l2, -650.0, 650.0)
        y = logistic_pair(z)
        pV = prepare(T, y, model)
        lmax = max(l1, l2)
        logratio = lmax + log(exp(l1 - lmax) + exp(l2 - lmax))
        ratio = exp(clamp(logratio, -40.0, log(0.2)))
        for factor in (1.0, 0.3, 3.0)
            rhoV = min(rhoL * ratio * factor, 0.4 * rhoL)
            etaV = clamp(rhoV / pV.mol_per_eta, 1.0e-15, 0.18)
            push!(guesses, [log(etaL), log(etaV), z])
        end
    end

    base_eta = isempty(liquid_etas) ? 0.45 : liquid_etas[1]
    for y1 in (0.02, 0.2, 0.5, 0.8, 0.98), etaV in (0.001, 0.01, 0.06)
        push!(guesses, [
            log(base_eta), log(etaV), log(y1) - log1p(-y1)
        ])
    end
    return guesses
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point. Returns common pressure,
normalized vapor composition and both molar densities. One-component
inputs and binary pure-composition endpoints use pure-fluid saturation.
No distinct coexistence solution is reported at or above a critical
endpoint. For multiple verified solutions, the lowest pressure is returned.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, model, masses = validate_parameters(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol)
    n = length(x)
    try
        active = findall(v -> v > 0.0, x)
        if length(active) == 1
            index = active[1]
            saturation = pure_saturation(T, pure_parameters(model, index))
            saturation === nothing &&
                return bubble_failure("no distinct pure-fluid saturation found", n)
            y = zeros(n)
            y[index] = 1.0
            return (
                P_Pa=saturation.P, y_vapor=y,
                rho_liquid_mol_m3=saturation.rhoL,
                rho_vapor_mol_m3=saturation.rhoV,
                converged=true, iterations=0,
                message="pure-fluid saturation"
            )
        end

        pL = prepare(T, x, model)
        prepared_isfinite(pL) ||
            return bubble_failure("nonfinite prepared parameters", n)
        structureL = density_structure(pL)
        guesses = bubble_initial_guesses(T, x, model, pL, structureL)
        candidates = NamedTuple[]
        for initial in guesses
            solution = bubble_newton(initial, T, x, model, pL)
            solution === nothing && continue
            candidate = verify_bubble(solution, T, x, model, pL, structureL)
            candidate === nothing && continue
            duplicate = any(
                abs(log(candidate.P_Pa / existing.P_Pa)) < 1.0e-6 &&
                maximum(abs.(candidate.y_vapor - existing.y_vapor)) < 1.0e-6
                for existing in candidates
            )
            duplicate || push!(candidates, candidate)
        end
        isempty(candidates) && return bubble_failure(
            "no distinct mechanically stable bubble point passed equilibrium checks", n)
        return candidates[argmin([candidate.P_Pa for candidate in candidates])]
    catch err
        err isa InterruptException && rethrow()
        return bubble_failure(error_message(err), n)
    end
end

end # module TitanPCSAFT