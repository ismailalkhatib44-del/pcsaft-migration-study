# Gross and Sadowski (2001), Table 1. Each tuple is one polynomial order:
# (coefficient for 1, coefficient for (mbar-1)/mbar,
#  coefficient for (mbar-1)*(mbar-2)/mbar^2).
const A_COEFFICIENTS = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)

const B_COEFFICIENTS = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real."))
    result = Float64(value)
    isfinite(result) && result > 0 ||
        throw(ArgumentError("$label must be finite and positive."))
    return result
end

function _nonnegative(value, label)
    value isa Real || throw(ArgumentError("$label must be real."))
    result = Float64(value)
    isfinite(result) && result >= 0 ||
        throw(ArgumentError("$label must be finite and nonnegative."))
    return result
end

function _vector(values, label)
    values isa AbstractVector ||
        throw(ArgumentError("$label must be a vector."))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$label must contain real numbers."))
    result = Float64.(collect(values))
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain only finite numbers."))
    return result
end

function _parameters(m, sigma, epsilon, kij)
    segments = _vector(m, "m")
    diameters = _vector(sigma, "sigma_A")
    energies = _vector(epsilon, "epsilon_K")
    n = length(segments)
    n > 0 || throw(ArgumentError("At least one component is required."))
    length(diameters) == n && length(energies) == n ||
        throw(ArgumentError("Component parameter vector lengths must agree."))
    all(v -> v > 0, segments) ||
        throw(ArgumentError("All segment numbers must be positive."))
    all(v -> v > 0, diameters) ||
        throw(ArgumentError("All segment diameters must be positive."))
    all(v -> v > 0, energies) ||
        throw(ArgumentError("All epsilon/k values must be positive."))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix."))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)."))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers."))
    interactions = Matrix{Float64}(kij)
    all(isfinite, interactions) ||
        throw(ArgumentError("kij must contain finite numbers."))
    for i in 1:n
        abs(interactions[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal."))
        interactions[i, i] = 0.0
        for j in (i + 1):n
            isapprox(interactions[i, j], interactions[j, i];
                     atol = 1.0e-12, rtol = 0.0) ||
                throw(ArgumentError("kij must be symmetric."))
            average = (interactions[i, j] + interactions[j, i]) / 2
            interactions[i, j] = average
            interactions[j, i] = average
        end
    end
    return Parameters(segments, diameters, energies, interactions)
end

function _composition(x, n)
    composition = _vector(x, "composition")
    length(composition) == n ||
        throw(ArgumentError("Composition and parameter vector lengths must agree."))
    all(v -> v >= 0, composition) ||
        throw(ArgumentError("Mole fractions must be nonnegative."))
    total = sum(composition)
    total > 0 && abs(total - 1) <= 1.0e-10 ||
        throw(ArgumentError("Mole fractions must sum to one (tolerance 1e-10)."))
    # Correct only accepted floating-point normalization error.
    return composition ./ total
end

function _masses(masses, n)
    values = _vector(masses, "molar_mass_g_mol")
    length(values) == n ||
        throw(ArgumentError("Molar-mass and parameter vector lengths must agree."))
    all(v -> v > 0, values) ||
        throw(ArgumentError("Molar masses must be positive."))
    return values
end

# This internal kernel deliberately permits independent, unnormalized,
# complex-valued mole fractions. A.33 requires unconstrained composition
# derivatives at fixed molecular number density.
function _kernel(T, x, p::Parameters)
    n = length(p.m)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    mbar = sum(x[i] * p.m[i] for i in 1:n)
    c = ntuple(j -> (pi / 6) *
                   sum(x[i] * p.m[i] * d[i]^(j - 1) for i in 1:n), 4)
    chain_weights = [x[i] * (p.m[i] - 1) for i in 1:n]
    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    a = ntuple(j -> A_COEFFICIENTS[j][1] +
                   f1 * A_COEFFICIENTS[j][2] +
                   f2 * A_COEFFICIENTS[j][3], 7)
    b = ntuple(j -> B_COEFFICIENTS[j][1] +
                   f1 * B_COEFFICIENTS[j][2] +
                   f2 * B_COEFFICIENTS[j][3], 7)
    da = ntuple(j -> j * a[j], 7)
    db = ntuple(j -> j * b[j], 7)
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sigma_ij = (p.sigma[i] + p.sigma[j]) / 2
        epsilon_ij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j])
        energy = epsilon_ij / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigma_ij^3
        s1 += weight * energy
        s2 += weight * energy^2
    end
    return (T = T, d = d, c = c, mbar = mbar,
            chain_weights = chain_weights, a = a, b = b,
            da = da, db = db, s1 = s1, s2 = s2)
end

function _poly(coefficients, argument)
    result = coefficients[end]
    for j in (length(coefficients) - 1):-1:1
        result = result * argument + coefficients[j]
    end
    return result
end

function _c1(mbar, eta)
    u = 1 - eta
    first = (8 * eta - 2 * eta^2) / u^4
    second = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (u^2 * (2 - eta)^2)
    return inv(1 + mbar * first + (1 - mbar) * second)
end

function _c2(mbar, eta, C1)
    u = 1 - eta
    return -C1^2 * (
        mbar * (-4 * eta^2 + 20 * eta + 8) / u^5 +
        (1 - mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u^3 * (2 - eta)^3)
    )
end

function _gminus1(d, zeta2, eta)
    u = 1 - eta
    q = d / 2
    return eta / u + q * 3 * zeta2 / u^2 +
           q^2 * 2 * zeta2^2 / u^3
end

# Reduced residual Helmholtz energy Ares/(N*kB*T) = Ares_molar/(R*T).
# Factoring the density from the moments removes the apparent singularity
# of A.6 at zero density; log1p also preserves the dilute-gas limit.
function _ares(k, number_density)
    c0, c1, c2, c3 = k.c
    r = number_density
    eta = r * c3
    u = 1 - eta
    zeta2 = r * c2
    ahs = 3 * r * c1 * c2 / (c0 * u) +
          r * c2^3 / (c0 * c3 * u^2) +
          (c2^3 / (c0 * c3^2) - 1) * log1p(-eta)
    ahc = k.mbar * ahs
    for i in eachindex(k.d)
        ahc -= k.chain_weights[i] * log1p(_gminus1(k.d[i], zeta2, eta))
    end
    C1 = _c1(k.mbar, eta)
    adisp = -2 * pi * r * _poly(k.a, eta) * k.s1 -
            pi * r * k.mbar * C1 * _poly(k.b, eta) * k.s2
    return ahc + adisp
end

# Analytical density derivative, Gross and Sadowski A.24--A.31.
function _zfactor(k, number_density)
    c0, c1, c2, c3 = k.c
    r = number_density
    eta = r * c3
    u = 1 - eta
    zeta2 = r * c2
    zhs = eta / u + 3 * r * c1 * c2 / (c0 * u^2) +
          (3 - eta) * r^2 * c2^3 / (c0 * u^3)
    zhc = k.mbar * zhs
    for i in eachindex(k.d)
        q = k.d[i] / 2
        g = 1 + _gminus1(k.d[i], zeta2, eta)
        rho_dg = eta / u^2 +
                 q * (3 * zeta2 / u^2 + 6 * zeta2 * eta / u^3) +
                 q^2 * (4 * zeta2^2 / u^3 + 6 * zeta2^2 * eta / u^4)
        zhc -= k.chain_weights[i] * rho_dg / g
    end
    C1 = _c1(k.mbar, eta)
    C2 = _c2(k.mbar, eta, C1)
    zdisp = -2 * pi * r * _poly(k.da, eta) * k.s1 -
            pi * r * k.mbar *
            (C1 * _poly(k.db, eta) + C2 * eta * _poly(k.b, eta)) * k.s2
    return 1 + zhc + zdisp
end

function _check_density(k, number_density)
    eta = number_density * k.c[4]
    isfinite(eta) && 0 <= eta < ETA_MAX ||
        throw(ArgumentError("Density must give a packing fraction in [0, pi/(3sqrt(2)))."))
    return nothing
end

function _chemical(k, number_density, x, p)
    a = _ares(k, number_density)
    z = _zfactor(k, number_density)
    isfinite(a) && isfinite(z) && z > 0 ||
        throw(CalculationError("Fugacity requires a finite state with positive pressure."))
    derivatives = zeros(length(x))
    step = 1.0e-20
    for j in eachindex(x)
        perturbed = ComplexF64.(x)
        perturbed[j] += complex(0.0, step)
        perturbed_kernel = _kernel(k.T, perturbed, p)
        derivatives[j] = imag(_ares(perturbed_kernel, number_density)) / step
    end
    weighted_derivative = sum(x .* derivatives)
    mu = [a + z - 1 + derivatives[j] - weighted_derivative
          for j in eachindex(x)]
    all(isfinite, mu) ||
        throw(CalculationError("Nonfinite residual chemical potential."))
    return (a = a, Z = z, mu = mu, lnphi = mu .- log(z))
end