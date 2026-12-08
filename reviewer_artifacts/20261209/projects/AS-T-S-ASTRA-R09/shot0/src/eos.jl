struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _number(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    result = Float64(value)
    isfinite(result) || throw(ArgumentError("$name must be finite"))
    return result
end

function _positive(value, name)
    result = _number(value, name)
    result > 0.0 || throw(ArgumentError("$name must be positive"))
    return result
end

function _vector(values, name)
    (values isa AbstractVector || values isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    return [_number(v, name) for v in values]
end

function _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    composition = _vector(x, "x")
    segments = _vector(m, "m")
    diameter = _vector(sigma_A, "sigma_A")
    energy = _vector(epsilon_K, "epsilon_K")
    n = length(composition)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    (length(segments) == n && length(diameter) == n && length(energy) == n) ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(v -> v >= 0.0, composition) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(composition)
    (total > 0.0 && abs(total - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= total
    all(v -> v > 0.0, segments) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, diameter) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, energy) ||
        throw(ArgumentError("segment energies must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a square matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij dimensions must match the component count"))
    interaction = [_number(kij[i, j], "kij") for i in 1:n, j in 1:n]
    for i in 1:n
        abs(interaction[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        interaction[i, i] = 0.0
        for j in (i + 1):n
            abs(interaction[i, j] - interaction[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            average = (interaction[i, j] + interaction[j, i]) / 2.0
            interaction[i, j] = average
            interaction[j, i] = average
        end
    end
    return T, composition, Parameters(segments, diameter, energy, interaction)
end

function _masses(values, n)
    masses = _vector(values, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    return masses
end

# This context is also evaluated with complex temperature or composition.
# Composition is deliberately NOT normalized here: chemical-potential
# derivatives are unconstrained partial derivatives at fixed number density.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [
        p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        for i in 1:n
    ]
    q = ntuple(j -> sum(x[i] * p.m[i] * d[i]^(j - 1) for i in 1:n), 4)
    q0, q1, q2, q3 = q
    mbar = q0
    f = (mbar - 1.0) / mbar
    g = (mbar - 2.0) / mbar
    a = ntuple(i -> A0[i] + f * A1[i] + f * g * A2[i], 7)
    b = ntuple(i -> B0[i] + f * B1[i] + f * g * B2[i], 7)
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2.0
        epsilonij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j])
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        reduced_energy = epsilonij / T
        s1 += weight * reduced_energy
        s2 += weight * reduced_energy^2
    end
    return (
        scale = (pi / 6.0) * NUMBER_DENSITY_FACTOR * q3,
        mbar = mbar,
        u = q1 * q2 / (q0 * q3),
        v = q2^3 / (q0 * q3^2),
        contact = [0.5 * d[i] * q2 / q3 for i in 1:n],
        chain_weight = [x[i] * (p.m[i] - 1.0) for i in 1:n],
        a = a,
        b = b,
        pref1 = -12.0 * s1 / q3,
        pref2 = -6.0 * mbar * s2 / q3,
    )
end

function _polynomial(coefficients, eta)
    value = coefficients[end]
    derivative = zero(value)
    for i in (length(coefficients) - 1):-1:1
        derivative = derivative * eta + value
        value = value * eta + coefficients[i]
    end
    return value, derivative
end

# Returns reduced residual Helmholtz energy and the TOTAL compressibility.
# Moment ratios eliminate removable zero-density singularities in A.6.
function _point(c, eta)
    w = 1.0 - eta
    ahs = 3.0 * c.u * eta / w +
          c.v * eta / w^2 + (c.v - 1.0) * log1p(-eta)
    zhs = eta / w + 3.0 * c.u * eta / w^2 +
          c.v * eta^2 * (3.0 - eta) / w^3
    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.contact)
        t = c.contact[i]
        gm1 = eta / w + 3.0 * t * eta / w^2 +
              2.0 * t^2 * eta^2 / w^3
        rho_dg = eta / w^2 +
                 3.0 * t * (eta / w^2 + 2.0 * eta^2 / w^3) +
                 2.0 * t^2 * (2.0 * eta^2 / w^3 + 3.0 * eta^3 / w^4)
        ahc -= c.chain_weight[i] * log1p(gm1)
        zhc -= c.chain_weight[i] * rho_dg / (1.0 + gm1)
    end
    i1, di1 = _polynomial(c.a, eta)
    i2, di2 = _polynomial(c.b, eta)
    part_a = (8.0 * eta - 2.0 * eta^2) / w^4
    part_b = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (w^2 * (2.0 - eta)^2)
    c1 = inv(1.0 + c.mbar * part_a + (1.0 - c.mbar) * part_b)
    # The inverse in C1 and the minus sign in dC1/deta are essential.
    c2 = -c1^2 * (
        c.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / w^5 +
        (1.0 - c.mbar) * (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (w^3 * (2.0 - eta)^3)
    )
    adisp = eta * (c.pref1 * i1 + c.pref2 * c1 * i2)
    zdisp = eta * (
        c.pref1 * (i1 + eta * di1) +
        c.pref2 * (c1 * (i2 + eta * di2) + c2 * eta * i2)
    )
    return (a = ahc + adisp, Z = 1.0 + zhc + zdisp,
            ahc = ahc, adisp = adisp, Zhc = zhc, Zdisp = zdisp)
end

function _check_eta(eta)
    (isfinite(eta) && 0.0 <= eta < ETA_MAX) ||
        throw(DomainError(eta, "packing fraction must lie below close packing"))
    return nothing
end

function _ares(T, rho, x, p)
    c = _context(T, x, p)
    return _point(c, rho * c.scale).a
end

function _thermo(T, rho, x, p)
    c = _context(T, x, p)
    values = _point(c, rho * c.scale)
    gradient = zeros(length(x))
    for i in eachindex(x)
        perturbed = ComplexF64.(x)
        perturbed[i] += im * COMPLEX_STEP
        gradient[i] = imag(_ares(T, rho, perturbed, p)) / COMPLEX_STEP
    end
    correction = sum(x .* gradient)
    mu = [
        values.a + values.Z - 1.0 + gradient[i] - correction
        for i in eachindex(x)
    ]
    return (a = values.a, Z = values.Z, mu = mu, context = c)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at specified molar density. Returns pressure in
Pa, total Z, residual Helmholtz energy in J/mol, and a convergence flag.
Zero density returns the exact ideal-gas limit. Negative computed pressures
are retained as mathematical EOS values; they are not equilibrium states.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, composition, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _number(rho_mol_m3, "molar density")
    rho >= 0.0 || throw(ArgumentError("molar density must be nonnegative"))
    c = _context(T, composition, p)
    eta = rho * c.scale
    _check_eta(eta)
    values = _point(c, eta)
    pressure = rho * R * T * values.Z
    energy = R * T * values.a
    success = all(isfinite, (pressure, values.Z, energy))
    return (
        P_Pa = pressure,
        Z = values.Z,
        Ares_J_mol = energy,
        converged = success,
        eta = eta,
        Z_hard_chain = values.Zhc,
        Z_dispersion = values.Zdisp,
    )
end