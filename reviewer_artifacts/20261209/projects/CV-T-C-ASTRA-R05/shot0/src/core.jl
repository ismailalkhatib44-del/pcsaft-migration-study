# Gross and Sadowski (2001), Table 1. Tuple index j represents power j-1.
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

struct _Isotherm{S}
    T::S
    mbar::S
    eta_per_rho::S
    shape1::S
    shape2::S
    dispersion1::S
    dispersion2::S
    contact::Vector{S}
    bonds::Vector{S}
    acoeff::NTuple{7,S}
    bcoeff::NTuple{7,S}
end

function _positive(value, name)
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$name must be finite and positive."))
    return v
end

function _positive_vector(values, n, name)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector."))
    length(values) == n ||
        throw(DimensionMismatch("$name must have $n entries."))
    result = Float64.(collect(values))
    all(v -> isfinite(v) && v > 0, result) ||
        throw(ArgumentError("$name entries must be finite and positive."))
    return result
end

_masses(mass, n) = _positive_vector(mass, n, "Molar mass in g/mol")

function _parameters(T_K, x, m, sigma, epsilon, kij)
    T = _positive(T_K, "Temperature")
    x isa AbstractVector ||
        throw(ArgumentError("Composition must be a vector."))
    n = length(x)
    n > 0 || throw(ArgumentError("At least one component is required."))
    composition = Float64.(collect(x))
    all(v -> isfinite(v) && v >= 0, composition) ||
        throw(ArgumentError("Mole fractions must be finite and nonnegative."))
    total = sum(composition)
    isfinite(total) && total > 0 && abs(total - 1) <= 1.0e-8 ||
        throw(ArgumentError("Mole fractions must sum to one within 1e-8."))
    composition ./= total

    segments = _positive_vector(m, n, "Segment number")
    diameters = _positive_vector(sigma, n, "Segment diameter in angstrom")
    energies = _positive_vector(epsilon, n, "Segment energy divided by k in K")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix."))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have dimensions ($n, $n)."))
    interactions = Matrix{Float64}(kij)
    all(isfinite, interactions) ||
        throw(ArgumentError("kij entries must be finite."))
    for i in 1:n
        abs(interactions[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal."))
        interactions[i, i] = 0.0
        for j in (i + 1):n
            abs(interactions[i, j] - interactions[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric."))
            value = (interactions[i, j] + interactions[j, i]) / 2
            interactions[i, j] = value
            interactions[j, i] = value
        end
    end
    return T, composition, _Model(segments, diameters, energies, interactions)
end

# This private kernel deliberately does not normalize composition:
# Appendix A.33 requires independent composition partial derivatives at
# fixed molecular (equivalently molar) density.
function _prepare(T, x, model::_Model)
    S = promote_type(typeof(T), eltype(x), Float64)
    temperature = convert(S, T)
    n = length(x)
    d = S[model.sigma[i] *
          (1 - 0.12 * exp(-3 * model.epsilon[i] / temperature)) for i in 1:n]
    s0 = zero(S)
    s1 = zero(S)
    s2 = zero(S)
    s3 = zero(S)
    for i in 1:n
        xm = x[i] * model.m[i]
        s0 += xm
        s1 += xm * d[i]
        s2 += xm * d[i]^2
        s3 += xm * d[i]^3
    end

    # A.6 rewritten using density-independent moment ratios. This also
    # supplies a nonsingular zero-density limit.
    shape1 = s1 * s2 / (s0 * s3)
    shape2 = s2^3 / (s0 * s3^2)
    eta_per_rho = (pi / 6) * N_A * ANGSTROM3 * s3

    sum1 = zero(S)
    sum2 = zero(S)
    for i in 1:n, j in 1:n
        sigmaij = (model.sigma[i] + model.sigma[j]) / 2
        eij = sqrt(model.epsilon[i] * model.epsilon[j]) *
              (1 - model.kij[i, j]) / temperature
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        sum1 += weight * eij
        sum2 += weight * eij^2
    end

    f1 = (s0 - 1) / s0
    f2 = f1 * (s0 - 2) / s0
    acoeff = ntuple(j -> A0[j] + f1 * A1[j] + f2 * A2[j], 7)
    bcoeff = ntuple(j -> B0[j] + f1 * B1[j] + f2 * B2[j], 7)
    contact = S[d[i] * s2 / (2 * s3) for i in 1:n]
    bonds = S[x[i] * (model.m[i] - 1) for i in 1:n]

    # Substitute number density = 6*eta/(pi*s3) in A.10.
    return _Isotherm{S}(temperature, s0, eta_per_rho, shape1, shape2,
                         12 * sum1 / s3, 6 * s0 * sum2 / s3,
                         contact, bonds, acoeff, bcoeff)
end

function _polynomial(coefficients, eta)
    value = coefficients[7]
    derivative = zero(value + eta)
    for j in 6:-1:1
        derivative = derivative * eta + value
        value = value * eta + coefficients[j]
    end
    return value, derivative
end

# Analytic Helmholtz energy and compressibility, A.4--A.31.
# Arithmetic remains analytic for complex-step differentiation.
function _at_eta(iso::_Isotherm, eta)
    q = 1 - eta
    q2 = q * q
    q3 = q2 * q
    q4 = q3 * q

    ahs = 3 * iso.shape1 * eta / q +
          iso.shape2 * eta / q2 +
          (iso.shape2 - 1) * log1p(-eta)
    zhs = eta / q +
          3 * iso.shape1 * eta / q2 +
          iso.shape2 * eta^2 * (3 - eta) / q3

    ahc = iso.mbar * ahs
    zhc = iso.mbar * zhs
    for i in eachindex(iso.contact)
        c = iso.contact[i]
        # g-1 avoids subtraction of nearly equal quantities at low density.
        gm1 = eta / q + 3 * c * eta / q2 + 2 * c^2 * eta^2 / q3
        rho_dg = eta / q2 +
                 c * (3 * eta / q2 + 6 * eta^2 / q3) +
                 c^2 * (4 * eta^2 / q3 + 6 * eta^3 / q4)
        ahc -= iso.bonds[i] * log1p(gm1)
        zhc -= iso.bonds[i] * rho_dg / (1 + gm1)
    end

    I1, dI1 = _polynomial(iso.acoeff, eta)
    I2, dI2 = _polynomial(iso.bcoeff, eta)

    C1 = inv(1 + iso.mbar * (8 * eta - 2 * eta^2) / q4 +
             (1 - iso.mbar) *
             (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (q2 * (2 - eta)^2))
    C2 = -C1^2 *
         (iso.mbar * (-4 * eta^2 + 20 * eta + 8) / (q4 * q) +
          (1 - iso.mbar) *
          (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          (q3 * (2 - eta)^3))

    adisp = -eta * (iso.dispersion1 * I1 + iso.dispersion2 * C1 * I2)
    zdisp = -eta *
            (iso.dispersion1 * (I1 + eta * dI1) +
             iso.dispersion2 * (C1 * (I2 + eta * dI2) + C2 * eta * I2))
    return (a=ahc + adisp, Z=1 + zhc + zdisp)
end

function _chemical_potential(T, rho, x, model, iso=_prepare(T, x, model))
    q = _at_eta(iso, rho * iso.eta_per_rho)
    partials = zeros(length(x))
    h = DERIVATIVE_STEP
    xc = ComplexF64.(x)
    for k in eachindex(x)
        xc[k] += im * h
        perturbed = _prepare(T, xc, model)
        partials[k] = imag(_at_eta(perturbed, rho * perturbed.eta_per_rho).a) / h
        xc[k] -= im * h
    end
    correction = sum(x .* partials)
    return [q.a + q.Z - 1 + partials[k] - correction for k in eachindex(x)]
end

function _gibbs_reduced(iso, eta)
    q = _at_eta(iso, eta)
    return q.Z > 0 ? q.a + q.Z - 1 - log(q.Z) : Inf
end