module PCSAFTFrozen

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_DENSITY_FACTOR = N_A * 1e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1e-10)

# Gross's full precision coefficients. The factors in B reproduce the
# Fortran coefficient construction, rather than differentiating I2 again.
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
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

# A small first-order forward differentiator. Each gradient is local to
# one evaluation; there is no shared mutable thermodynamic state.
struct Dual
    value::Float64
    gradient::Vector{Float64}
end

function basis(value, index, dimension)
    gradient = zeros(dimension)
    gradient[index] = 1.0
    return Dual(Float64(value), gradient)
end

Base.:+(a::Dual, b::Dual) =
    Dual(a.value + b.value, a.gradient + b.gradient)
Base.:+(a::Dual, b::Real) = Dual(a.value + b, a.gradient)
Base.:+(a::Real, b::Dual) = b + a
Base.:-(a::Dual) = Dual(-a.value, -a.gradient)
Base.:-(a::Dual, b::Dual) = a + (-b)
Base.:-(a::Dual, b::Real) = a + (-b)
Base.:-(a::Real, b::Dual) = a + (-b)
Base.:*(a::Dual, b::Dual) =
    Dual(a.value * b.value,
         b.value * a.gradient + a.value * b.gradient)
Base.:*(a::Dual, b::Real) = Dual(a.value * b, a.gradient * b)
Base.:*(a::Real, b::Dual) = b * a
Base.inv(a::Dual) =
    Dual(inv(a.value), (-inv(a.value)^2) * a.gradient)
Base.:/(a::Dual, b::Dual) = a * inv(b)
Base.:/(a::Real, b::Dual) = a * inv(b)
Base.:/(a::Dual, b::Real) = a * inv(b)

function Base.:^(a::Dual, exponent::Integer)
    if exponent == 0
        return Dual(1.0, zeros(length(a.gradient)))
    elseif exponent == 1
        return a
    end
    return Dual(a.value^exponent,
                (exponent * a.value^(exponent - 1)) * a.gradient)
end

Base.exp(a::Dual) = begin
    value = exp(a.value)
    Dual(value, value * a.gradient)
end
Base.log(a::Dual) = Dual(log(a.value), a.gradient / a.value)
Base.log1p(a::Dual) =
    Dual(log1p(a.value), a.gradient / (1 + a.value))

function positive_scalar(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    result = Float64(value)
    isfinite(result) && result > 0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return result
end

function parameter_vector(values, label, n; positive=true)
    (values isa AbstractVector || values isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(values) == n ||
        throw(DimensionMismatch("$label must have $n entries"))
    result = Float64.(collect(values))
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain finite values"))
    if positive
        all(v -> v > 0, result) ||
            throw(ArgumentError("$label must contain positive values"))
    end
    return result
end

function validate_parameters(T, x, m, sigma, epsilon, kij)
    temperature = positive_scalar(T, "T_K")
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    composition = parameter_vector(x, "x", n; positive=false)
    all(v -> v >= 0, composition) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(composition)
    total > 0 && abs(total - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= total

    segments = parameter_vector(m, "m", n)
    diameters = parameter_vector(sigma, "sigma_A", n)
    energies = parameter_vector(epsilon, "epsilon_K", n)

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    interactions = Matrix{Float64}(kij)
    all(isfinite, interactions) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(interactions[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        interactions[i, i] = 0.0
        for j in (i + 1):n
            abs(interactions[i, j] - interactions[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            value = (interactions[i, j] + interactions[j, i]) / 2
            interactions[i, j] = value
            interactions[j, i] = value
        end
    end
    return temperature, composition, segments, diameters, energies, interactions
end

function coefficients(mean_segments)
    f1 = 1 - 1 / mean_segments
    f2 = f1 * (1 - 2 / mean_segments)
    a = [row[1] + f1 * row[2] + f2 * row[3] for row in A_COEFF]
    b = [row[1] + f1 * row[2] + f2 * row[3] for row in B_COEFF]
    return a, b
end

"""
Reduced residual Helmholtz energy Ares/(N*k*T).

rho is molecular number density in angstrom^-3. This function is also
evaluated with unconstrained composition Dual variables, as required by
the chemical-potential expression in equation A.33.
"""
function helmholtz(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1 - 0.12 * exp(-3 * epsilon[i] / T)) for i in 1:n]

    mean_segments = 0.0
    q0 = 0.0
    q1 = 0.0
    q2 = 0.0
    q3 = 0.0
    for i in 1:n
        weight = x[i] * m[i]
        mean_segments += weight
        q0 += weight
        q1 += weight * d[i]
        q2 += weight * d[i]^2
        q3 += weight * d[i]^3
    end
    q0 *= pi / 6
    q1 *= pi / 6
    q2 *= pi / 6
    q3 *= pi / 6
    eta = rho * q3
    w = 1 - eta

    # Algebraically equivalent to A.6, with the powers of rho cancelled.
    # This form also has a well-defined zero-density limit.
    hard_sphere =
        3 * q1 * q2 / q0 * rho / w +
        q2^3 / (q0 * q3) * rho / w^2 +
        (q2^3 / (q0 * q3^2) - 1) * log1p(-eta)

    hard_chain = mean_segments * hard_sphere
    for i in 1:n
        contact = d[i] / 2
        g_minus_one =
            eta / w +
            3 * contact * rho * q2 / w^2 +
            2 * (contact * rho * q2)^2 / w^3
        hard_chain += x[i] * (1 - m[i]) * log1p(g_minus_one)
    end

    a, b = coefficients(mean_segments)
    I1 = a[7]
    I2 = b[7]
    for j in 6:-1:1
        I1 = I1 * eta + a[j]
        I2 = I2 * eta + b[j]
    end

    # Corrected equation A.11: the entire expression is inverted.
    C1 = inv(1 +
             mean_segments * (8 * eta - 2 * eta^2) / w^4 +
             (1 - mean_segments) *
             (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (w * (2 - eta))^2)

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        diameter = (sigma[i] + sigma[j]) / 2
        energy = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * diameter^3
        order1 += weight * energy
        order2 += weight * energy^2
    end
    dispersion =
        -2 * pi * rho * I1 * order1 -
        pi * rho * mean_segments * C1 * I2 * order2
    return hard_chain + dispersion
end

struct EOSContext
    T::Float64
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    d::Vector{Float64}
    q::NTuple{4,Float64}
    mean_segments::Float64
    a::Vector{Float64}
    b::Vector{Float64}
    order1::Float64
    order2::Float64
    pressure_scale::Float64
end

function context(T, x, m, sigma, epsilon, kij)
    d = [sigma[i] * (1 - 0.12 * exp(-3 * epsilon[i] / T))
         for i in eachindex(x)]
    q = ntuple(j -> (pi / 6) *
                    sum(x[i] * m[i] * d[i]^(j - 1) for i in eachindex(x)), 4)
    mean_segments = sum(x .* m)
    a, b = coefficients(mean_segments)
    order1 = 0.0
    order2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        diameter = (sigma[i] + sigma[j]) / 2
        energy = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * diameter^3
        order1 += weight * energy
        order2 += weight * energy^2
    end
    pressure_scale = K_B * T * 1e30 / q[4]
    return EOSContext(T, x, m, sigma, epsilon, kij, d, q,
                      mean_segments, a, b, order1, order2, pressure_scale)
end

function checked_context(T, x, m, sigma, epsilon, kij)
    return context(validate_parameters(T, x, m, sigma, epsilon, kij)...)
end

# Pressure and its analytic derivative with respect to eta. No numerical
# differentiation is used for density roots.
function pressure_eta(c::EOSContext, eta::Float64)
    w = 1 - eta
    mm = c.mean_segments
    q0, q1, q2, q3 = c.q
    ratio1 = q1 * q2 / (q0 * q3)
    ratio2 = q2^3 / (q0 * q3^2)

    zhs = mm * (eta / w +
                3 * ratio1 * eta / w^2 +
                ratio2 * eta^2 * (3 - eta) / w^3)
    zhs_prime = mm * (1 / w^2 +
                      3 * ratio1 * (1 + eta) / w^3 +
                      6 * ratio2 * eta / w^4)

    zchain = 0.0
    zchain_prime = 0.0
    for i in eachindex(c.x)
        contact = c.d[i] / 2
        aa = 3 * contact * q2 / q3
        bb = 2 * (contact * q2 / q3)^2
        g = 1 / w + aa * eta / w^2 + bb * eta^2 / w^3
        gp = 1 / w^2 + aa * (1 + eta) / w^3 +
             bb * eta * (2 + eta) / w^4
        gpp = 2 / w^3 + 2 * aa * (2 + eta) / w^4 +
              2 * bb * (1 + 4 * eta + eta^2) / w^5
        factor = c.x[i] * (1 - c.m[i])
        logarithmic_derivative = gp / g
        zchain += factor * eta * logarithmic_derivative
        zchain_prime += factor *
            (logarithmic_derivative +
             eta * (gpp / g - logarithmic_derivative^2))
    end

    I2 = 0.0
    E1 = 0.0
    E2 = 0.0
    E1_prime = 0.0
    E2_prime = 0.0
    for j in 0:6
        power = eta^j
        I2 += c.b[j + 1] * power
        E1 += c.a[j + 1] * (j + 1) * power
        E2 += c.b[j + 1] * (j + 1) * power
        if j > 0
            derivative_power = eta^(j - 1)
            E1_prime += c.a[j + 1] * j * (j + 1) * derivative_power
            E2_prime += c.b[j + 1] * j * (j + 1) * derivative_power
        end
    end

    denominator = 1 + mm * (8 * eta - 2 * eta^2) / w^4 +
        (1 - mm) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (w * (2 - eta))^2
    denominator_prime =
        mm * (-4 * eta^2 + 20 * eta + 8) / w^5 +
        (1 - mm) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (w * (2 - eta))^3
    denominator_second =
        mm * (-12 * eta^2 + 72 * eta + 60) / w^6 +
        (1 - mm) *
        (-6 * eta^4 - 48 * eta^3 + 288 * eta^2 - 480 * eta + 264) /
        (w * (2 - eta))^4

    C1 = inv(denominator)
    C2 = -C1^2 * denominator_prime
    C3 = 2 * C2^2 / C1 - C1^2 * denominator_second

    dispersion_factor =
        -2 * pi * E1 * c.order1 -
        pi * c.order2 * mm * (C2 * I2 * eta + C1 * E2)
    dispersion_factor_prime =
        -2 * pi * E1_prime * c.order1 -
        pi * c.order2 * mm *
        (C3 * I2 * eta + 2 * C2 * E2 + C1 * E2_prime)
    zdsp = eta / q3 * dispersion_factor
    zdsp_prime = (dispersion_factor + eta * dispersion_factor_prime) / q3

    Z = 1 + zhs + zchain + zdsp
    Z_prime = zhs_prime + zchain_prime + zdsp_prime
    P = c.pressure_scale * eta * Z
    derivative = c.pressure_scale * (Z + eta * Z_prime)
    return P, Z, derivative
end

const ETA_GRID = vcat(
    [0.0],
    exp.(range(log(1e-14), log(0.01); length=128)),
    collect(range(0.01, ETA_MAX; length=641))[2:end],
)

function spinodals(c::EOSContext)
    result = Float64[]
    previous_eta = ETA_GRID[1]
    previous_derivative = pressure_eta(c, previous_eta)[3]
    for eta in ETA_GRID[2:end]
        derivative = pressure_eta(c, eta)[3]
        if isfinite(previous_derivative) && isfinite(derivative)
            if derivative == 0
                push!(result, eta)
            elseif signbit(previous_derivative) != signbit(derivative)
                lo = previous_eta
                hi = eta
                flo = previous_derivative
                for iteration in 1:70
                    mid = (lo + hi) / 2
                    fm = pressure_eta(c, mid)[3]
                    isfinite(fm) || break
                    if fm == 0
                        lo = mid
                        hi = mid
                        break
                    elseif signbit(fm) == signbit(flo)
                        lo = mid
                        flo = fm
                    else
                        hi = mid
                    end
                end
                push!(result, (lo + hi) / 2)
            end
        end
        previous_eta = eta
        previous_derivative = derivative
    end
    sort!(result)
    filtered = Float64[]
    for value in result
        if isempty(filtered) || abs(value - filtered[end]) > 1e-10
            push!(filtered, value)
        end
    end
    return filtered
end

function pressure_root(c, target, lower, upper)
    plo = pressure_eta(c, lower)[1]
    phi = pressure_eta(c, upper)[1]
    flo = plo - target
    fraction = clamp((target - plo) / (phi - plo), 0.05, 0.95)
    eta = lower + fraction * (upper - lower)
    best_eta = eta
    best_error = Inf

    for iteration in 1:150
        pressure, _, derivative = pressure_eta(c, eta)
        error = pressure - target
        if abs(error) < best_error
            best_eta = eta
            best_error = abs(error)
        end
        tolerance = max(1e-11 * target,
                        32 * eps(Float64) *
                        max(target, abs(c.pressure_scale * eta)))
        if abs(error) <= tolerance
            return eta
        end
        if signbit(error) == signbit(flo)
            lower = eta
            flo = error
        else
            upper = eta
        end
        proposal = eta - error / derivative
        if !isfinite(proposal) || !(lower < proposal < upper)
            proposal = (lower + upper) / 2
        end
        if proposal == eta
            proposal = (lower + upper) / 2
        end
        eta = proposal
    end
    return best_eta
end

function density_roots(c, target, turning_points=spinodals(c))
    boundaries = vcat([0.0], turning_points, [ETA_MAX])
    result = Float64[]
    for j in 1:(length(boundaries) - 1)
        lo = boundaries[j]
        hi = boundaries[j + 1]
        plo = pressure_eta(c, lo)[1]
        phi = pressure_eta(c, hi)[1]
        if !(isfinite(plo) && isfinite(phi))
            continue
        end
        flo = plo - target
        fhi = phi - target
        root = NaN
        if flo == 0
            root = lo
        elseif fhi == 0
            root = hi
        elseif signbit(flo) != signbit(fhi)
            root = pressure_root(c, target, lo, hi)
        end
        if isfinite(root) && root > 0
            pressure, Z, derivative = pressure_eta(c, root)
            if isfinite(pressure) && isfinite(Z) && Z > 0 &&
               derivative > 0 && abs(pressure / target - 1) <= 1e-8
                push!(result, root)
            end
        end
    end
    sort!(result)
    filtered = Float64[]
    for eta in result
        if isempty(filtered) ||
           abs(eta - filtered[end]) >
           1e-8 * max(eta, filtered[end], 1e-12)
            push!(filtered, eta)
        end
    end
    return filtered
end

function failed_state(n, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, P_Pa=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN,
        Gres_J_mol=NaN, lnphi=fill(NaN, n), eta=NaN,
        dP_drho_Pa_m3_mol=NaN, pressure_residual=Inf,
        converged=false, message=message,
    )
end

function state_at_eta(c, eta, mass, target)
    n = length(c.x)
    dimension = n + 2
    rho = eta / c.q[4]
    rho_dual = basis(rho, 1, dimension)
    T_dual = basis(c.T, 2, dimension)
    x_dual = [basis(c.x[i], i + 2, dimension) for i in 1:n]
    energy = helmholtz(T_dual, rho_dual, x_dual,
                      c.m, c.sigma, c.epsilon, c.kij)
    a = energy.value
    arho = energy.gradient[1]
    aT = energy.gradient[2]
    ax = energy.gradient[3:end]
    Z = 1 + rho * arho
    if !(isfinite(a) && isfinite(Z) && Z > 0 &&
         all(isfinite, energy.gradient))
        return failed_state(n, "nonfinite thermodynamic derivatives or nonpositive Z")
    end

    pressure = Z * rho * K_B * c.T * 1e30
    residual = abs(pressure / target - 1)
    if residual > 1e-8
        return failed_state(n, "density solution failed the final pressure check")
    end
    mean_composition_derivative = sum(c.x .* ax)
    lnphi = a .+ (Z - 1) .+ ax .-
            mean_composition_derivative .- log(Z)
    if !all(isfinite, lnphi)
        return failed_state(n, "nonfinite fugacity coefficients")
    end

    Ares = R * c.T * a
    Hres = R * c.T * (-c.T * aT + Z - 1)
    # The disclosed entropy rows use an ideal gas at the same T,density.
    # A.47 converts this quantity to an ideal-gas reference at the same T,P.
    Sres = R * (-a - c.T * aT)
    Sres_TP = Sres + R * log(Z)
    Gres = R * c.T * (a + Z - 1 - log(Z))
    molar_density = rho / NUMBER_DENSITY_FACTOR
    mass_density = molar_density * sum(c.x .* mass) / 1000
    derivative = pressure_eta(c, eta)[3] * c.q[4] * NUMBER_DENSITY_FACTOR

    return (
        rho_mol_m3=molar_density, rho_kg_m3=mass_density,
        Z=Z, P_Pa=pressure, Ares_J_mol=Ares,
        Hres_J_mol=Hres, Sres_J_mol_K=Sres,
        Sres_TP_J_mol_K=Sres_TP, Gres_J_mol=Gres,
        lnphi=lnphi, eta=eta, dP_drho_Pa_m3_mol=derivative,
        pressure_residual=residual, converged=true, message="converged",
    )
end

function solve_state(c, P, mass, phase, turning_points=spinodals(c))
    roots = density_roots(c, P, turning_points)
    isempty(roots) &&
        return failed_state(length(c.x), "no converged mechanically stable density root")

    if phase == "vapor"
        eta = first(roots)
    elseif phase == "liquid"
        eta = last(roots)
    else
        best = Inf
        eta = NaN
        for root in roots
            rho = root / c.q[4]
            a = helmholtz(c.T, rho, c.x, c.m, c.sigma, c.epsilon, c.kij)
            Z = pressure_eta(c, root)[2]
            gibbs = a + Z - 1 - log(Z)
            if isfinite(gibbs) && gibbs < best
                best = gibbs
                eta = root
            end
        end
        isfinite(eta) ||
            return failed_state(length(c.x), "no finite Gibbs energy among density roots")
    end
    return state_at_eta(c, eta, mass, P)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Homogeneous non-associating PC-SAFT state. phase is "stable", "vapor", or
"liquid". Vapor/liquid select the lowest/highest mechanically stable
density root; stable selects minimum residual Gibbs energy at fixed x.
Returns SI properties, lnphi, and a convergence flag. Sres_J_mol_K uses
an ideal gas at the same T,density, matching the disclosed entropy rows.
Sres_TP_J_mol_K uses an ideal gas at the same T,P (equation A.47).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    P = positive_scalar(P_Pa, "P_Pa")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    c = checked_context(T_K, x, m, sigma_A, epsilon_K, kij)
    mass = parameter_vector(molar_mass_g_mol, "molar_mass_g_mol", length(c.x))
    return solve_state(c, P, mass, phase)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the EOS at fixed molar density. Zero density returns the ideal
gas limit. Negative pressures on metastable/unstable isotherms are
returned as EOS values; no phase stability is implied by converged=true.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    c = checked_context(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    density = Float64(rho_mol_m3)
    isfinite(density) && density >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    rho = density * NUMBER_DENSITY_FACTOR
    eta = rho * c.q[4]
    eta < ETA_MAX ||
        throw(ArgumentError("density exceeds the segment close-packing domain"))
    P, Z, derivative_eta = pressure_eta(c, eta)
    a = helmholtz(c.T, rho, c.x, c.m, c.sigma, c.epsilon, c.kij)
    successful = all(isfinite, (P, Z, a, derivative_eta))
    return (
        P_Pa=P, Z=Z, Ares_J_mol=R * c.T * a,
        eta=eta,
        dP_drho_Pa_m3_mol=derivative_eta * c.q[4] * NUMBER_DENSITY_FACTOR,
        converged=successful,
        message=successful ? "evaluated" : "nonfinite EOS value",
    )
end

function logsumexp(values)
    maximum_value = maximum(values)
    return maximum_value + log(sum(exp(v - maximum_value) for v in values))
end

function logistic(value)
    if value >= 0
        return 1 / (1 + exp(-value))
    end
    e = exp(value)
    return e / (1 + e)
end

logit(value) = log(value) - log1p(-value)

function failed_bubble(message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, fugacity_residual=Inf,
        pressure_residual_liquid=Inf, pressure_residual_vapor=Inf,
        iterations=0, message=message,
    )
end

function bubble_result(P, y, liquid, vapor, error, iterations)
    return (
        P_Pa=P, y_vapor=y ./ sum(y),
        rho_liquid_mol_m3=liquid.rho_mol_m3,
        rho_vapor_mol_m3=vapor.rho_mol_m3,
        converged=true, fugacity_residual=error,
        pressure_residual_liquid=liquid.pressure_residual,
        pressure_residual_vapor=vapor.pressure_residual,
        iterations=iterations, message="converged",
    )
end

function bubble_residual(cL, mass, spinsL, u, v)
    isfinite(u) && isfinite(v) && abs(v) <= 35 ||
        return nothing
    P = exp(u)
    isfinite(P) && P > 0 || return nothing
    y1 = logistic(v)
    y = [y1, 1 - y1]
    minimum(y) > 0 || return nothing

    liquid = solve_state(cL, P, mass, "liquid", spinsL)
    liquid.converged || return nothing
    cV = context(cL.T, y, cL.m, cL.sigma, cL.epsilon, cL.kij)
    vapor = solve_state(cV, P, mass, "vapor")
    vapor.converged || return nothing

    # Excludes the ubiquitous homogeneous solution of the equilibrium
    # equations without ruling out an azeotrope with distinct densities.
    liquid.rho_mol_m3 > vapor.rho_mol_m3 * 1.001 ||
        return nothing
    r = log.(cL.x) + liquid.lnphi - log.(y) - vapor.lnphi
    all(isfinite, r) || return nothing
    return (r=r, L=liquid, V=vapor, y=y, P=P)
end

function bubble_column(cL, mass, spinsL, u, v, current, column)
    step = 1e-4
    du = column == 1 ? step : 0.0
    dv = column == 2 ? step : 0.0
    plus = bubble_residual(cL, mass, spinsL, u + du, v + dv)
    minus = bubble_residual(cL, mass, spinsL, u - du, v - dv)
    if plus !== nothing && minus !== nothing
        return (plus.r - minus.r) / (2 * step)
    elseif plus !== nothing
        return (plus.r - current.r) / step
    elseif minus !== nothing
        return (current.r - minus.r) / step
    end
    return nothing
end

function bubble_line_search(cL, mass, spinsL, u, v, current, direction)
    all(isfinite, direction) || return nothing
    limiter = max(1.0, abs(direction[1]) / 1.5, abs(direction[2]) / 2.5)
    step = direction / limiter
    old_norm = sum(abs2, current.r)
    for j in 0:16
        fraction = 2.0^(-j)
        next_u = u + fraction * step[1]
        next_v = clamp(v + fraction * step[2], -35.0, 35.0)
        candidate = bubble_residual(cL, mass, spinsL, next_u, next_v)
        if candidate !== nothing &&
           sum(abs2, candidate.r) < old_norm * (1 - 1e-4 * fraction)
            return (u=next_u, v=next_v, evaluation=candidate)
        end
    end
    return nothing
end

function newton_bubble(cL, mass, spinsL, initial_u, initial_v)
    u = initial_u
    v = clamp(initial_v, -35.0, 35.0)
    current = bubble_residual(cL, mass, spinsL, u, v)
    current === nothing && return nothing

    for iteration in 1:75
        error = maximum(abs.(current.r))
        if error <= 2e-9
            return bubble_result(current.P, current.y,
                                 current.L, current.V, error, iteration)
        end

        first_column = bubble_column(cL, mass, spinsL, u, v, current, 1)
        second_column = bubble_column(cL, mass, spinsL, u, v, current, 2)
        next = nothing
        if first_column !== nothing && second_column !== nothing
            J = hcat(first_column, second_column)
            if all(isfinite, J)
                direction = try
                    if abs(det(J)) > 1e-12
                        -(J \ current.r)
                    else
                        -((transpose(J) * J + 1e-6 * I) \
                          (transpose(J) * current.r))
                    end
                catch
                    [NaN, NaN]
                end
                next = bubble_line_search(cL, mass, spinsL, u, v,
                                          current, direction)
            end
        end

        if next === nothing
            # A damped fugacity substitution supplies a second direction
            # when the Newton Jacobian becomes poorly conditioned.
            logweights = log.(current.y) + current.r
            logtotal = logsumexp(logweights)
            target_y1 = clamp(exp(logweights[1] - logtotal),
                              1e-14, 1 - 1e-14)
            direction = [logtotal, logit(target_y1) - v]
            next = bubble_line_search(cL, mass, spinsL, u, v,
                                      current, direction)
        end
        next === nothing && return nothing
        u = next.u
        v = next.v
        current = next.evaluation
    end
    return nothing
end

function pure_bubble(c, mass, spins, active)
    length(spins) >= 2 ||
        return failed_bubble("no subcritical pure-fluid coexistence interval")
    maximum_vapor_pressure = pressure_eta(c, first(spins))[1]
    minimum_liquid_pressure = max(0.0, pressure_eta(c, last(spins))[1])
    upper = maximum_vapor_pressure * (1 - 1e-9)
    lower = max(maximum_vapor_pressure * 1e-10,
                minimum_liquid_pressure + maximum_vapor_pressure * 1e-10)
    if !(isfinite(lower) && isfinite(upper) && 0 < lower < upper)
        return failed_bubble("no positive pure-fluid coexistence interval")
    end

    function residual(P)
        liquid = solve_state(c, P, mass, "liquid", spins)
        vapor = solve_state(c, P, mass, "vapor", spins)
        if !(liquid.converged && vapor.converged &&
             liquid.rho_mol_m3 > vapor.rho_mol_m3 * 1.001)
            return nothing
        end
        value = liquid.lnphi[active] - vapor.lnphi[active]
        return (value=value, L=liquid, V=vapor)
    end

    samples = sort!(unique(vcat(
        exp.(range(log(lower), log(upper); length=100)),
        collect(range(lower, upper; length=100)),
    )))
    previous = nothing
    previous_P = NaN
    for P in samples
        current = residual(P)
        current === nothing && continue
        if abs(current.value) <= 2e-9
            return bubble_result(P, copy(c.x), current.L, current.V,
                                 abs(current.value), 0)
        end
        if previous !== nothing &&
           signbit(current.value) != signbit(previous.value)
            lo = previous_P
            hi = P
            flo = previous.value
            for iteration in 1:100
                mid = (lo + hi) / 2
                candidate = residual(mid)
                candidate === nothing &&
                    return failed_bubble("pure-fluid branch disappeared during saturation solve")
                if abs(candidate.value) <= 2e-9
                    return bubble_result(mid, copy(c.x), candidate.L, candidate.V,
                                         abs(candidate.value), iteration)
                end
                if signbit(candidate.value) == signbit(flo)
                    lo = mid
                    flo = candidate.value
                else
                    hi = mid
                end
            end
            return failed_bubble("pure-fluid saturation solve did not converge")
        end
        previous = current
        previous_P = P
    end
    return failed_bubble("pure-fluid saturation fugacities could not be bracketed")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary vapor-liquid bubble point. Solves both logarithmic
fugacity equalities with independently solved, mechanically stable
liquid and vapor density roots. Pure endpoints use a saturation solve.
A failed calculation returns converged=false and a diagnostic message.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    cL = checked_context(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(cL.x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    mass = parameter_vector(molar_mass_g_mol, "molar_mass_g_mol", 2)
    spinsL = spinodals(cL)
    if cL.x[1] == 0 || cL.x[2] == 0
        active = cL.x[1] > 0 ? 1 : 2
        return pure_bubble(cL, mass, spinsL, active)
    end

    # Estimate fugacities from EOS liquid roots at several probe
    # pressures. This needs neither named compounds nor critical-property
    # correlations. Low-pressure estimates naturally initialize an
    # enriched vapor; additional probes cover compressed liquid branches.
    minimum_liquid_pressure =
        length(spinsL) >= 2 ?
        max(0.0, pressure_eta(cL, last(spinsL))[1]) : 0.0

    probes = cL.pressure_scale .* [1e-8, 1e-5, 0.001, 0.01, 0.03, 0.06]
    if minimum_liquid_pressure > 0
        append!(probes, minimum_liquid_pressure .* [1.01, 1.2, 2.0])
    end
    seeds = Tuple{Float64,Float64}[]
    for probe in probes
        probe > minimum_liquid_pressure || continue
        liquid = solve_state(cL, probe, mass, "liquid", spinsL)
        liquid.converged || continue
        logf = log.(cL.x) + liquid.lnphi .+ log(probe)
        estimate = logsumexp(logf)
        y1 = clamp(exp(logf[1] - estimate), 1e-14, 1 - 1e-14)
        if isfinite(estimate)
            for factor in (1.0, 0.6, 0.25, 1.5, 2.5)
                push!(seeds, (estimate + log(factor), logit(y1)))
            end
        end
    end

    # Generic additional starts are useful when a liquid probe lies on
    # the only density branch. These are algorithmic starts, not fitted
    # state or component constants.
    for fraction in (0.002, 0.01, 0.04, 0.12)
        for y1 in (0.98, 0.85, 0.5, 0.15, 0.02)
            push!(seeds, (log(cL.pressure_scale * fraction), logit(y1)))
        end
    end

    for (u, v) in seeds
        result = newton_bubble(cL, mass, spinsL, u, v)
        result === nothing || return result
    end
    return failed_bubble("no distinct vapor-liquid bubble point converged from the EOS starts")
end

end