# Gross and Sadowski (2001), Appendix A, non-associating PC-SAFT.
# The coefficients retain the precision of the supplied Gross source.
# The b coefficients include the source's factors 2, ..., 7 exactly once.

const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

const BP = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    sigma3::Matrix{Float64}
    energy::Matrix{Float64}
end

function _positive(value, label)
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _parameter_vector(values, label)
    values isa AbstractVector || values isa Tuple ||
        throw(ArgumentError("$label must be a vector"))
    v = Float64.(collect(values))
    all(t -> isfinite(t) && t > 0, v) ||
        throw(ArgumentError("$label entries must be finite and positive"))
    return v
end

function _model(m, sigma, epsilon, kij)
    mv = _parameter_vector(m, "segment number")
    sv = _parameter_vector(sigma, "segment diameter in angstrom")
    ev = _parameter_vector(epsilon, "epsilon/k in kelvin")
    n = length(mv)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(sv) == n && length(ev) == n ||
        throw(ArgumentError("component parameter vectors must have equal lengths"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a symmetric matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij dimensions must match the component count"))
    K = Matrix{Float64}(kij)
    all(isfinite, K) || throw(ArgumentError("kij entries must be finite"))
    for i in 1:n
        abs(K[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        K[i, i] = 0.0
        for j in 1:(i - 1)
            isapprox(K[i, j], K[j, i]; atol = 1e-12, rtol = 1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            average = (K[i, j] + K[j, i]) / 2
            K[i, j] = average
            K[j, i] = average
        end
    end
    sigma3 = [((sv[i] + sv[j]) / 2)^3 for i in 1:n, j in 1:n]
    energy = [(1 - K[i, j]) * sqrt(ev[i]) * sqrt(ev[j])
              for i in 1:n, j in 1:n]
    all(isfinite, sigma3) && all(isfinite, energy) ||
        throw(DomainError(m, "parameter magnitudes exceed working precision"))
    return _Model(mv, sv, ev, K, sigma3, energy)
end

function _composition(values, n)
    values isa AbstractVector || values isa Tuple ||
        throw(ArgumentError("composition must be a vector"))
    length(values) == n ||
        throw(ArgumentError("composition length must match the component count"))
    x = Float64.(collect(values))
    all(t -> isfinite(t) && t >= 0, x) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    total = sum(x)
    total > 0 && abs(total - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return x ./ total
end

function _masses(values, n)
    masses = _parameter_vector(values, "molar mass in g/mol")
    length(masses) == n ||
        throw(ArgumentError("molar mass length must match the component count"))
    return masses
end

# Intentionally accepts complex T or unconstrained complex mole fractions.
# Normalization is performed only at the external boundary, never while
# differentiating. This preserves the composition derivatives in A.33.
function _prepare(T, x, model)
    n = length(model.m)
    d = [model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
         for i in 1:n]
    mbar = sum(x[i] * model.m[i] for i in 1:n)
    c = ntuple(j -> (pi / 6) *
               sum(x[i] * model.m[i] * d[i]^(j - 1) for i in 1:n), 4)
    f1 = 1 - 1 / mbar
    f2 = f1 * (1 - 2 / mbar)
    a = ntuple(j -> AP[j][1] + f1 * AP[j][2] + f2 * AP[j][3], 7)
    b = ntuple(j -> BP[j][1] + f1 * BP[j][2] + f2 * BP[j][3], 7)
    order1 = sum(x[i] * x[j] * model.m[i] * model.m[j] *
                 model.sigma3[i, j] * (model.energy[i, j] / T)
                 for i in 1:n, j in 1:n)
    order2 = sum(x[i] * x[j] * model.m[i] * model.m[j] *
                 model.sigma3[i, j] * (model.energy[i, j] / T)^2
                 for i in 1:n, j in 1:n)
    all(isfinite, c) && all(isfinite, (mbar, order1, order2)) ||
        throw(DomainError(T, "thermodynamic intermediates exceed working precision"))
    return (T = T, x = x, model = model, d = d, mbar = mbar,
            c = c, a = a, b = b, order1 = order1, order2 = order2)
end

function _series(coefficients, eta)
    value = coefficients[7]
    for j in 6:-1:1
        value = value * eta + coefficients[j]
    end
    return value
end

# d(eta*I)/d(eta); no eta^(-1) terms occur at zero density.
function _weighted_series(coefficients, eta)
    value = 7 * coefficients[7]
    for j in 6:-1:1
        value = value * eta + j * coefficients[j]
    end
    return value
end

function _c12(eta, mbar)
    s = 1 - eta
    F = (8 * eta - 2 * eta^2) / s^4
    G = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (s * (2 - eta))^2
    # Corrected A.11: the complete right-hand expression is inverted.
    c1 = 1 / (1 + mbar * F + (1 - mbar) * G)
    c2 = -c1^2 * (
        mbar * (-4 * eta^2 + 20 * eta + 8) / s^5 +
        (1 - mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (s * (2 - eta))^3
    )
    return c1, c2
end

# Returns g-1 and rho*dg/drho for an i-i contact.
# v=(d_i/2)*zeta_2. This form remains regular at rho=0.
function _contact(eta, v)
    s = 1 - eta
    gm1 = eta / s + 3 * v / s^2 + 2 * v^2 / s^3
    rg = eta / s^2 +
         3 * v * (1 / s^2 + 2 * eta / s^3) +
         v^2 * (4 / s^3 + 6 * eta / s^4)
    return gm1, rg
end

function _ares_pack(pack, rho)
    c0, c1, c2, c3 = pack.c
    eta = rho * c3
    s = 1 - eta
    q1 = c1 * c2 / (c0 * c3)
    q2 = c2^3 / (c0 * c3^2)

    # Algebraic A.6 with density-independent moment ratios, avoiding
    # divisions by rho and cancellation of very small density moments.
    ahs = 3 * q1 * eta / s + q2 * eta / s^2 +
          (q2 - 1) * log1p(-eta)
    chain = zero(eta + pack.mbar)
    for i in eachindex(pack.x)
        v = (pack.d[i] / 2) * rho * c2
        gm1, _ = _contact(eta, v)
        chain += pack.x[i] * (1 - pack.model.m[i]) * log1p(gm1)
    end
    I1 = _series(pack.a, eta)
    I2 = _series(pack.b, eta)
    C1, _ = _c12(eta, pack.mbar)
    dispersion = -2 * pi * rho * I1 * pack.order1 -
                 pi * rho * pack.mbar * C1 * I2 * pack.order2
    return pack.mbar * ahs + chain + dispersion
end

_ares(T, rho, x, model) = _ares_pack(_prepare(T, x, model), rho)

# Analytic density derivative of the same Helmholtz expression:
# Z=1+rho*dares/drho. Only the final pressure conversion is dimensional.
function _pressure_pack(pack, rho)
    c0, c1, c2, c3 = pack.c
    eta = rho * c3
    s = 1 - eta
    q1 = c1 * c2 / (c0 * c3)
    q2 = c2^3 / (c0 * c3^2)
    zhs = eta / s + 3 * q1 * eta / s^2 +
          q2 * eta^2 * (3 - eta) / s^3
    zchain = zero(eta + pack.mbar)
    for i in eachindex(pack.x)
        v = (pack.d[i] / 2) * rho * c2
        gm1, rg = _contact(eta, v)
        zchain += pack.x[i] * (1 - pack.model.m[i]) * rg / (1 + gm1)
    end
    D1 = _weighted_series(pack.a, eta)
    D2 = _weighted_series(pack.b, eta)
    I2 = _series(pack.b, eta)
    C1, C2 = _c12(eta, pack.mbar)
    zdisp = -2 * pi * rho * D1 * pack.order1 -
            pi * rho * pack.mbar * pack.order2 *
            (C1 * D2 + C2 * eta * I2)
    Z = 1 + pack.mbar * zhs + zchain + zdisp
    P = Z * rho * KB * pack.T * 1e30
    return P, Z
end

_pressure_eta(pack, eta) = first(_pressure_pack(pack, eta / pack.c[4]))

function _dpeta(pack, eta)
    return imag(_pressure_eta(pack, eta + im * COMPLEX_STEP)) / COMPLEX_STEP
end

# Complex-step differentiation of analytic Helmholtz expressions uses
# standard-library arithmetic only and avoids finite-difference subtraction.
function _lnphi(pack, rho, a, Z)
    n = length(pack.x)
    derivatives = zeros(n)
    for k in 1:n
        xc = ComplexF64.(pack.x)
        xc[k] += im * COMPLEX_STEP
        derivatives[k] = imag(_ares(pack.T, rho, xc, pack.model)) /
                         COMPLEX_STEP
    end
    projection = sum(pack.x .* derivatives)
    common = a + Z - 1 - log(Z) - projection
    return derivatives .+ common
end

function _at_eta(pack, eta)
    rho = eta / pack.c[4]
    P, Z = _pressure_pack(pack, rho)
    isfinite(P) && isfinite(Z) && Z > 0 || return nothing
    a = _ares_pack(pack, rho)
    isfinite(a) || return nothing
    lnphi = _lnphi(pack, rho, a, Z)
    all(isfinite, lnphi) || return nothing
    return (
        eta = eta,
        rho_mol_m3 = rho / NUMBER_DENSITY_PER_MOLAR,
        P = P,
        Z = Z,
        a = a,
        lnphi = lnphi,
    )
end