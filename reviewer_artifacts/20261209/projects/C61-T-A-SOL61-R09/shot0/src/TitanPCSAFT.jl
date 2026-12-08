module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
const A_COEFF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const B_COEFF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

# Internal first-order forward differentiation. This differentiates the
# Helmholtz expression, including unconstrained composition derivatives.
# No numerical composition or temperature differentiation is used for
# homogeneous-state thermodynamic properties.
struct Differential <: Number
    value::Float64
    gradient::Vector{Float64}
end

primal(a::Real) = Float64(a)
primal(a::Differential) = a.value

function seed(v::Real, index::Int, dimension::Int)
    g = zeros(dimension)
    g[index] = 1.0
    return Differential(Float64(v), g)
end

Base.:+(a::Differential, b::Differential) =
    Differential(a.value + b.value, a.gradient + b.gradient)
Base.:+(a::Differential, b::Real) =
    Differential(a.value + b, copy(a.gradient))
Base.:+(a::Real, b::Differential) = b + a
Base.:-(a::Differential) =
    Differential(-a.value, -a.gradient)
Base.:-(a::Differential, b::Differential) =
    Differential(a.value - b.value, a.gradient - b.gradient)
Base.:-(a::Differential, b::Real) =
    Differential(a.value - b, copy(a.gradient))
Base.:-(a::Real, b::Differential) =
    Differential(a - b.value, -b.gradient)
Base.:*(a::Differential, b::Differential) =
    Differential(a.value * b.value,
                 b.value * a.gradient + a.value * b.gradient)
Base.:*(a::Differential, b::Real) =
    Differential(a.value * b, b * a.gradient)
Base.:*(a::Real, b::Differential) = b * a
Base.:/(a::Differential, b::Differential) =
    Differential(a.value / b.value,
                 (a.gradient - (a.value / b.value) * b.gradient) / b.value)
Base.:/(a::Differential, b::Real) =
    Differential(a.value / b, a.gradient / b)
Base.:/(a::Real, b::Differential) =
    Differential(a / b.value, (-a / b.value^2) * b.gradient)

function Base.:^(a::Differential, n::Integer)
    if n == 0
        return Differential(1.0, zeros(length(a.gradient)))
    elseif n == 1
        return Differential(a.value, copy(a.gradient))
    end
    return Differential(a.value^n, (n * a.value^(n - 1)) * a.gradient)
end

Base.exp(a::Differential) =
    Differential(exp(a.value), exp(a.value) * a.gradient)
Base.log(a::Differential) =
    Differential(log(a.value), a.gradient / a.value)
Base.log1p(a::Differential) =
    Differential(log1p(a.value), a.gradient / (1.0 + a.value))

function positive_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    f = Float64(v)
    isfinite(f) && f > 0.0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return f
end

function positive_vector(v, n, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    length(v) == n ||
        throw(DimensionMismatch("$name must contain $n entries"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name entries must be real"))
    f = Float64.(collect(v))
    all(t -> isfinite(t) && t > 0.0, f) ||
        throw(ArgumentError("$name entries must be finite and positive"))
    return f
end

function validated_inputs(T, x, m, sigma, epsilon, kij; mw=nothing)
    temp = positive_scalar(T, "temperature")
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    all(t -> t isa Real, x) ||
        throw(ArgumentError("composition entries must be real"))
    composition = Float64.(collect(x))
    all(t -> isfinite(t) && t >= 0.0, composition) ||
        throw(ArgumentError("composition entries must be finite and nonnegative"))
    total = sum(composition)
    isfinite(total) && total > 0.0 && abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= total

    segments = positive_vector(m, n, "m")
    diameters = positive_vector(sigma, n, "sigma_A")
    energies = positive_vector(epsilon, n, "epsilon_K")
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be $n by $n"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij entries must be real"))
    interactions = Float64.(Matrix(kij))
    all(isfinite, interactions) ||
        throw(ArgumentError("kij entries must be finite"))
    for i in 1:n
        abs(interactions[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        interactions[i, i] = 0.0
        for j in (i + 1):n
            abs(interactions[i, j] - interactions[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            average = (interactions[i, j] + interactions[j, i]) / 2.0
            interactions[i, j] = average
            interactions[j, i] = average
        end
    end
    masses = mw === nothing ? nothing :
        positive_vector(mw, n, "molar_mass_g_mol")
    params = (m=segments, sigma=diameters, epsilon=energies,
              kij=interactions)
    return temp, composition, params, masses
end

function diameter_moments(T, x, p)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        w = x[i] * p.m[i]
        s0 = s0 + w
        s1 = s1 + w * d[i]
        s2 = s2 + w * d[i]^2
        s3 = s3 + w * d[i]^3
    end
    return d, s0, s1, s2, s3
end

# All densities supplied here are mol/m3. Only the local number density
# is converted to molecules/angstrom^3.
function helmholtz_core(T, rho_mol, x, p)
    n = length(x)
    d, s0, s1, s2, s3 = diameter_moments(T, x, p)
    rho_number = rho_mol * NUMBER_DENSITY_FACTOR
    eta = (pi / 6.0) * rho_number * s3
    eta_value = primal(eta)
    isfinite(eta_value) && 0.0 <= eta_value < ETA_MAX ||
        throw(DomainError(eta_value, "packing fraction outside physical domain"))
    u = 1.0 - eta
    zeta2 = (pi / 6.0) * rho_number * s2
    mbar = s0

    # Algebraically equivalent to A.6, with density cancelled from the
    # moment ratios. This stays well conditioned as density approaches zero.
    c = s1 * s2 / (s0 * s3)
    b = s2^3 / (s0 * s3^2)
    ahs = 3.0 * c * eta / u + b * eta / u^2 +
          (b - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * c * eta / u^2 +
          b * eta^2 * (3.0 - eta) / u^3

    ahc = mbar * ahs
    zhc = mbar * zhs
    for i in 1:n
        q = d[i] / 2.0
        gminus = eta / u + q * 3.0 * zeta2 / u^2 +
                 q^2 * 2.0 * zeta2^2 / u^3
        g = 1.0 + gminus
        rhodg = eta / u^2 +
                q * (3.0 * zeta2 / u^2 + 6.0 * zeta2 * eta / u^3) +
                q^2 * (4.0 * zeta2^2 / u^3 +
                       6.0 * zeta2^2 * eta / u^4)
        chain_weight = x[i] * (p.m[i] - 1.0)
        ahc = ahc - chain_weight * log1p(gminus)
        zhc = zhc - chain_weight * rhodg / g
    end

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    ai = [A_COEFF[i][1] + f1 * A_COEFF[i][2] +
          f2 * A_COEFF[i][3] for i in 1:7]
    bi = [B_COEFF[i][1] + f1 * B_COEFF[i][2] +
          f2 * B_COEFF[i][3] for i in 1:7]

    i1 = ai[7]
    i2 = bi[7]
    di1 = 7.0 * ai[7]
    di2 = 7.0 * bi[7]
    for i in 6:-1:1
        i1 = i1 * eta + ai[i]
        i2 = i2 * eta + bi[i]
        di1 = di1 * eta + i * ai[i]
        di2 = di2 * eta + i * bi[i]
    end

    h1 = (8.0 * eta - 2.0 * eta^2) / u^4
    h2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
          2.0 * eta^4) / (u^2 * (2.0 - eta)^2)
    c1 = 1.0 / (1.0 + mbar * h1 + (1.0 - mbar) * h2)
    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - mbar) * (2.0 * eta^3 + 12.0 * eta^2 -
                       48.0 * eta + 40.0) /
        (u^3 * (2.0 - eta)^3)
    )

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) *
              (1.0 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        mix1 = mix1 + weight * eij
        mix2 = mix2 + weight * eij^2
    end

    adisp = -2.0 * pi * rho_number * i1 * mix1 -
            pi * rho_number * mbar * c1 * i2 * mix2
    zdisp = -2.0 * pi * rho_number * di1 * mix1 -
            pi * rho_number * mbar *
            (c1 * di2 + c2 * eta * i2) * mix2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta,
            ahc=ahc, adisp=adisp)
end

function thermodynamics(T, rho, x, p)
    n = length(x)
    dimension = n + 2
    tj = seed(T, 1, dimension)
    rj = seed(rho, 2, dimension)
    xj = [seed(x[i], i + 2, dimension) for i in 1:n]
    core = helmholtz_core(tj, rj, xj, p)
    a = core.a.value
    z = primal(core.Z)
    ax = core.a.gradient[3:end]
    weighted_ax = sum(x[i] * ax[i] for i in 1:n)
    mu = [a + z - 1.0 + ax[i] - weighted_ax for i in 1:n]
    pressure = R * T * rho * z
    all(isfinite, mu) && isfinite(a) && isfinite(z) &&
        isfinite(pressure) && isfinite(core.a.gradient[1]) ||
        throw(DomainError(rho, "nonfinite thermodynamic evaluation"))
    return (a=a, Z=z, eta=primal(core.eta), mu=mu,
            aT=core.a.gradient[1], arho=core.a.gradient[2],
            P=pressure)
end

pressure_value(T, rho, x, p) =
    R * T * rho * helmholtz_core(T, rho, x, p).Z

function pressure_and_slope(T, rho, x, p)
    rj = Differential(Float64(rho), [1.0])
    core = helmholtz_core(T, rj, x, p)
    pressure = R * T * rj * core.Z
    return pressure.value, pressure.gradient[1]
end

function density_scale(T, x, p)
    _, _, _, _, s3 = diameter_moments(T, x, p)
    return (pi / 6.0) * NUMBER_DENSITY_FACTOR * s3
end

# Bisection maintains a bracket through to floating-point resolution.
function bracket_root(f, left, right; ftol=0.0)
    fl = f(left)
    fr = f(right)
    abs(fl) <= ftol && return left
    abs(fr) <= ftol && return right
    signbit(fl) != signbit(fr) ||
        throw(ArgumentError("root is not bracketed"))
    for iteration in 1:120
        middle = left + (right - left) / 2.0
        (middle == left || middle == right) &&
            return abs(fl) < abs(fr) ? left : right
        fm = f(middle)
        isfinite(fm) ||
            throw(DomainError(middle, "nonfinite root residual"))
        abs(fm) <= ftol && return middle
        if signbit(fm) == signbit(fl)
            left = middle
            fl = fm
        else
            right = middle
            fr = fm
        end
    end
    return abs(fl) < abs(fr) ? left : right
end

# Locate spinodals first and bracket pressure roots on the resulting
# monotonic intervals. The dilute logarithmic grid resolves vapor roots;
# the dense grid resolves liquid branches.
function density_roots(T, P, x, p)
    scale = density_scale(T, x, p)
    cap = ETA_MAX * (1.0 - 1.0e-10)
    etas = vcat([0.0],
                exp.(collect(range(log(1.0e-12), log(0.01), length=100))),
                collect(range(0.01, cap, length=650))[2:end])
    boundaries = [0.0]
    previous_rho = 0.0
    _, previous_slope = pressure_and_slope(T, previous_rho, x, p)
    for index in 2:length(etas)
        rho = etas[index] / scale
        _, slope = pressure_and_slope(T, rho, x, p)
        isfinite(slope) ||
            throw(DomainError(rho, "nonfinite pressure derivative"))
        if signbit(slope) != signbit(previous_slope)
            stationary = bracket_root(
                r -> pressure_and_slope(T, r, x, p)[2],
                previous_rho, rho)
            push!(boundaries, stationary)
        elseif slope == 0.0
            push!(boundaries, rho)
        end
        previous_rho = rho
        previous_slope = slope
    end
    push!(boundaries, cap / scale)
    sort!(boundaries)
    unique!(boundaries)

    candidates = Float64[]
    tolerance = max(1.0e-7, P * 1.0e-11)
    f(r) = pressure_value(T, r, x, p) - P
    for i in 1:(length(boundaries) - 1)
        left, right = boundaries[i], boundaries[i + 1]
        fl, fr = f(left), f(right)
        if abs(fl) <= tolerance && left > 0.0
            push!(candidates, left)
        end
        if signbit(fl) != signbit(fr)
            push!(candidates, bracket_root(f, left, right; ftol=tolerance))
        end
        if abs(fr) <= tolerance && right > 0.0
            push!(candidates, right)
        end
    end

    roots = Float64[]
    for rho in sort(candidates)
        actual_pressure, slope = pressure_and_slope(T, rho, x, p)
        if slope > 0.0 &&
           abs(actual_pressure - P) <= max(1.0e-5, P * 1.0e-8)
            if isempty(roots) || abs(rho - roots[end]) > 1.0e-8 * rho
                push!(roots, rho)
            end
        end
    end
    return roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous non-associating PC-SAFT isotherm at fixed molar
density. Returns pressure in Pa, total Z, and residual Helmholtz energy
in J/mol. Negative isotherm pressures are permitted and reported.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, composition, p, _ =
        validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = positive_scalar(rho_mol_m3, "molar density")
    core = helmholtz_core(T, rho, composition, p)
    pressure = R * T * rho * core.Z
    energy = R * T * core.a
    isfinite(pressure) && isfinite(energy) && isfinite(core.Z) ||
        throw(DomainError(rho, "nonfinite pressure evaluation"))
    return (P_Pa=pressure, Z=core.Z, Ares_J_mol=energy,
            eta=core.eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous root. `phase` is "vapor",
"liquid", or "stable". Stable selects the lowest molar Gibbs energy
among roots at the specified composition; it does not perform a flash.

Sres_J_mol_K uses the fixed-(T,density) ideal-gas reference of the
supplied public results. Sres_PT_J_mol_K also supplies the fixed-(T,P)
reference, differing by R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, composition, p, masses = validated_inputs(
        T_K, x, m, sigma_A, epsilon_K, kij; mw=molar_mass_g_mol)
    P = positive_scalar(P_Pa, "pressure")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    selection = lowercase(String(phase))
    selection in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    roots = density_roots(T, P, composition, p)
    isempty(roots) &&
        throw(ErrorException("no mechanically stable density root was found"))

    if selection == "vapor"
        rho = first(roots)
    elseif selection == "liquid"
        rho = last(roots)
    else
        gibbs = Float64[]
        for r in roots
            q = thermodynamics(T, r, composition, p)
            push!(gibbs, q.a + q.Z - 1.0 - log(q.Z))
        end
        rho = roots[argmin(gibbs)]
    end

    q = thermodynamics(T, rho, composition, p)
    q.Z > 0.0 || throw(DomainError(q.Z, "fugacity requires positive Z"))
    lnphi = q.mu .- log(q.Z)
    ares = R * T * q.a
    hres = R * T * (q.Z - 1.0 - T * q.aT)
    sres = R * (-q.a - T * q.aT)
    sres_pt = sres + R * log(q.Z)
    rhomass = rho * sum(composition .* masses) * 1.0e-3
    residual = abs(q.P - P) / P
    converged = residual <= 1.0e-8 &&
                all(isfinite, lnphi) && isfinite(hres) && isfinite(sres)
    return (rho_mol_m3=rho, rho_kg_m3=rhomass, Z=q.Z,
            Ares_J_mol=ares, Hres_J_mol=hres, Sres_J_mol_K=sres,
            Sres_PT_J_mol_K=sres_pt, Gres_PT_J_mol=R * T *
                (q.a + q.Z - 1.0 - log(q.Z)),
            lnphi=lnphi, mu_res_over_RT=q.mu, eta=q.eta,
            P_Pa=q.P, pressure_residual=residual, converged=converged)
end

function logistic(v)
    if v >= 0.0
        return 1.0 / (1.0 + exp(-v))
    end
    e = exp(v)
    return e / (1.0 + e)
end

logit(y) = log(y) - log1p(-y)

function coexistence_residual(T, x, p, variables)
    rho_l = exp(variables[1])
    rho_v = exp(variables[2])
    isfinite(rho_l) && isfinite(rho_v) && rho_v > 0.0 &&
        rho_l > 1.002 * rho_v ||
        throw(DomainError(rho_l, "coexistence densities are not distinct"))
    if length(x) == 1
        y = [1.0]
    else
        y1 = logistic(variables[3])
        0.0 < y1 < 1.0 ||
            throw(DomainError(y1, "vapor composition at numerical boundary"))
        y = [y1, 1.0 - y1]
    end
    l = thermodynamics(T, rho_l, x, p)
    v = thermodynamics(T, rho_v, y, p)

    # Equality of absolute chemical potentials. The common RT factor and
    # ideal-gas temperature terms cancel. This avoids log(Z) at negative
    # trial pressures during the nonlinear solve.
    residual = [
        log(x[i]) + variables[1] + l.mu[i] -
        log(y[i]) - variables[2] - v.mu[i] for i in eachindex(x)
    ]
    push!(residual, (l.P - v.P) / (R * T * sqrt(rho_l * rho_v)))
    all(isfinite, residual) ||
        throw(DomainError(rho_l, "nonfinite coexistence residual"))
    return residual, l, v, y
end

function safe_coexistence_residual(T, x, p, variables)
    try
        return coexistence_residual(T, x, p, variables)
    catch error
        if error isa DomainError || error isa OverflowError
            return nothing
        end
        rethrow()
    end
end

function coexistence_jacobian(T, x, p, variables, residual)
    n = length(variables)
    jacobian = zeros(n, n)
    h = 1.0e-4
    for j in 1:n
        plus = copy(variables)
        minus = copy(variables)
        plus[j] += h
        minus[j] -= h
        fp = safe_coexistence_residual(T, x, p, plus)
        fm = safe_coexistence_residual(T, x, p, minus)
        if fp !== nothing && fm !== nothing
            jacobian[:, j] = (fp[1] - fm[1]) / (2.0 * h)
        elseif fp !== nothing
            jacobian[:, j] = (fp[1] - residual) / h
        elseif fm !== nothing
            jacobian[:, j] = (residual - fm[1]) / h
        else
            return nothing
        end
    end
    return jacobian
end

function acceptable_coexistence(T, x, p, variables, evaluation)
    residual, l, v, y = evaluation
    rho_l = exp(variables[1])
    rho_v = exp(variables[2])
    pressure = (l.P + v.P) / 2.0
    pressure > 0.0 || return nothing
    abs(l.P - v.P) / max(pressure, 1.0) <= 1.0e-7 || return nothing
    maximum(abs.(residual[1:length(x)])) <= 1.0e-8 || return nothing
    _, sl = pressure_and_slope(T, rho_l, x, p)
    _, sv = pressure_and_slope(T, rho_v, y, p)
    sl > 0.0 && sv > 0.0 || return nothing
    return (P=pressure, rho_l=rho_l, rho_v=rho_v, y=y,
            residual=maximum(abs.(residual)))
end

function solve_coexistence(T, x, p, rho_l, rho_v, y)
    rho_l > 1.002 * rho_v > 0.0 || return nothing
    variables = [log(rho_l), log(rho_v)]
    if length(x) == 2
        y1 = clamp(y[1], 1.0e-12, 1.0 - 1.0e-12)
        push!(variables, logit(y1))
    end
    evaluation = safe_coexistence_residual(T, x, p, variables)
    evaluation === nothing && return nothing

    for iteration in 1:90
        residual = evaluation[1]
        if maximum(abs.(residual)) < 2.0e-10
            return acceptable_coexistence(T, x, p, variables, evaluation)
        end
        jacobian = coexistence_jacobian(T, x, p, variables, residual)
        jacobian === nothing && return nothing
        merit = sum(abs2, residual)
        accepted = false

        # Newton first, then regularized least squares if a step is poorly
        # conditioned. All candidates use the same thermodynamic residual.
        for damping in (0.0, 1.0e-6, 1.0e-3, 0.1)
            step = try
                if damping == 0.0
                    -(jacobian \ residual)
                else
                    -((transpose(jacobian) * jacobian +
                       damping * I) \ (transpose(jacobian) * residual))
                end
            catch
                continue
            end
            all(isfinite, step) || continue
            largest = maximum(abs.(step))
            if largest > 2.0
                step *= 2.0 / largest
            end
            fraction = 1.0
            for search_iteration in 1:24
                candidate = variables + fraction * step
                next = safe_coexistence_residual(T, x, p, candidate)
                if next !== nothing &&
                   sum(abs2, next[1]) < merit * (1.0 - 1.0e-4 * fraction)
                    variables = candidate
                    evaluation = next
                    accepted = true
                    break
                end
                fraction *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function subset_parameters(p, index)
    return (m=[p.m[index]], sigma=[p.sigma[index]],
            epsilon=[p.epsilon[index]], kij=zeros(1, 1))
end

function saturation(T, p)
    x = [1.0]
    scale = density_scale(T, x, p)
    roots = density_roots(T, 1.0, x, p)
    if length(roots) >= 2
        rho_l = last(roots)
        l = thermodynamics(T, rho_l, x, p)
        rho_v = rho_l * exp(l.mu[1])
        if isfinite(rho_v) && 0.0 < rho_v < 0.9 * rho_l
            solution = solve_coexistence(T, x, p, rho_l, rho_v, x)
            solution !== nothing && return solution
        end
    end

    for eta_l in (0.4, 0.5, 0.3, 0.6)
        rho_l = eta_l / scale
        l = thermodynamics(T, rho_l, x, p)
        guessed_rho = rho_l * exp(clamp(l.mu[1], -40.0, 0.0))
        guessed_rho = clamp(guessed_rho, 1.0e-12 / scale, 0.2 / scale)
        if guessed_rho < 0.9 * rho_l
            solution = solve_coexistence(T, x, p, rho_l, guessed_rho, x)
            solution !== nothing && return solution
        end
        for eta_v in (0.001, 0.01, 0.04, 0.10)
            solution = solve_coexistence(
                T, x, p, rho_l, eta_v / scale, x)
            solution !== nothing && return solution
        end
    end
    return nothing
end

function vapor_guess(T, x, p, previous)
    scale_l = density_scale(T, x, p)
    rho_l = min(previous.rho_l, 0.70 / scale_l)
    l = thermodynamics(T, rho_l, x, p)
    v = thermodynamics(T, previous.rho_v, previous.y, p)
    logs = [log(x[i]) + l.mu[i] - v.mu[i] for i in 1:2]
    largest = maximum(logs)
    weights = exp.(logs .- largest)
    total = sum(weights)
    y = weights ./ total
    logrho_v = log(rho_l) + largest + log(total)
    rho_v = exp(clamp(logrho_v, -40.0, log(0.85 * rho_l)))
    scale_v = density_scale(T, y, p)
    rho_v = min(rho_v, 0.70 / scale_v)
    return rho_l, rho_v, y
end

# Follow the bubble branch from the less volatile pure endpoint.
# The volatility score is an initialization heuristic only; it never
# changes the EOS or the equilibrium equations.
function continuation_bubble(T, target_x, p)
    scores = [p.epsilon[i] * (1.0 + log1p(p.m[i])) for i in 1:2]
    light = argmin(scores)
    heavy = 3 - light
    initial = saturation(T, subset_parameters(p, heavy))
    initial === nothing && return nothing
    initial_y = zeros(2)
    initial_y[heavy] = 1.0
    previous = (rho_l=initial.rho_l, rho_v=initial.rho_v, y=initial_y)
    target = target_x[light]
    position = 0.0
    step = min(0.03, target)
    solution = nothing

    for iteration in 1:240
        next_position = min(target, position + step)
        new_x = zeros(2)
        new_x[light] = next_position
        new_x[heavy] = 1.0 - next_position
        rho_l, rho_v, y = vapor_guess(T, new_x, p, previous)
        candidate = solve_coexistence(T, new_x, p, rho_l, rho_v, y)
        if candidate === nothing
            candidate = solve_coexistence(
                T, new_x, p, rho_l, previous.rho_v, y)
        end
        if candidate === nothing
            step *= 0.5
            step < 1.0e-5 && return nothing
            continue
        end

        solution = candidate
        previous = candidate
        position = next_position
        position >= target && return solution
        step = min(0.06, 1.3 * step, target - position)
    end
    return nothing
end

function multistart_bubble(T, x, p)
    scale_l = density_scale(T, x, p)
    scores = [p.epsilon[i] * (1.0 + log1p(p.m[i])) for i in 1:2]
    light = argmin(scores)
    for eta_l in (0.40, 0.30, 0.50)
        rho_l = eta_l / scale_l
        for light_fraction in (0.90, 0.98, 0.65, 0.10)
            y = zeros(2)
            y[light] = light_fraction
            y[3 - light] = 1.0 - light_fraction
            scale_v = density_scale(T, y, p)
            for eta_v in (0.005, 0.03, 0.10)
                rho_v = eta_v / scale_v
                solution = solve_coexistence(T, x, p, rho_l, rho_v, y)
                solution !== nothing && return solution
            end
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid coexistence at a specified liquid
composition. Uses equality of pressure and each component's chemical
potential, with distinct mechanically stable phase densities.
Pure endpoints are supported when a saturation state exists.
Failure raises a clear error.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p, _ = validated_inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        mw=molar_mass_g_mol)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    active = findall(t -> t > 0.0, x)
    if length(active) == 1
        solution = saturation(T, subset_parameters(p, active[1]))
        solution === nothing &&
            throw(ErrorException("no distinct pure-endpoint saturation state found"))
        y = copy(x)
    else
        solution = continuation_bubble(T, x, p)
        if solution === nothing
            solution = multistart_bubble(T, x, p)
        end
        solution === nothing &&
            throw(ErrorException("binary bubble calculation did not converge to distinct stable phases"))
        y = solution.y ./ sum(solution.y)
    end

    l = thermodynamics(T, solution.rho_l, x, p)
    v = thermodynamics(T, solution.rho_v, y, p)
    pressure = (l.P + v.P) / 2.0
    fugacity_residual = maximum([
        abs(log(x[i]) + log(solution.rho_l) + l.mu[i] -
            log(y[i]) - log(solution.rho_v) - v.mu[i])
        for i in active
    ])
    pressure_residual = abs(l.P - v.P) / max(pressure, 1.0)
    converged = pressure > 0.0 &&
                solution.rho_l > 1.002 * solution.rho_v > 0.0 &&
                pressure_residual <= 1.0e-7 &&
                fugacity_residual <= 1.0e-8
    return (P_Pa=pressure, y_vapor=y,
            rho_liquid_mol_m3=solution.rho_l,
            rho_vapor_mol_m3=solution.rho_v,
            pressure_residual=pressure_residual,
            fugacity_residual=fugacity_residual, converged=converged)
end

end