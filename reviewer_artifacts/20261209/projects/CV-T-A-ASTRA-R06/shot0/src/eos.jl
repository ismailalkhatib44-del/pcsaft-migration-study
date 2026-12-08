# Gross and Sadowski (2001), Table 1. Each tuple is ordered by polynomial
# degree 0:6. No component parameters or calculated states are embedded here.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585)

# This construction intentionally does not normalize x. Composition derivatives
# in Appendix A are unconstrained derivatives at fixed molecular density.
function make_isotherm(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T)) for i in 1:n]
    s0 = sum(x[i] * p.m[i] for i in 1:n)
    s1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    f1 = (s0 - 1.0) / s0
    f2 = f1 * (s0 - 2.0) / s0
    ai = ntuple(j -> A0[j] + f1 * A1[j] + f2 * A2[j], 7)
    bi = ntuple(j -> B0[j] + f1 * B1[j] + f2 * B2[j], 7)

    e1 = zero(T + x[1])
    e2 = zero(e1)
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij_over_T = sqrt(p.epsilon[i] * p.epsilon[j]) *
                    (1.0 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        e1 += weight * eij_over_T
        e2 += weight * eij_over_T^2
    end
    return (
        T = T, x = x, m = p.m, d = d, mb = s0,
        c = (pi / 6.0) * NUMBER_DENSITY_FACTOR * s3,
        hsA = s1 * s2 / (s0 * s3),
        hsB = s2^3 / (s0 * s3^2),
        s2s3 = s2 / s3,
        ai = ai, bi = bi, e1 = e1, e2 = e2,
    )
end

# Return I(eta) and d(eta*I)/deta, without negative powers at zero density.
function polynomial_pair(coefficients, eta)
    value = coefficients[7]
    derivative = 7.0 * coefficients[7]
    for j in 6:-1:1
        value = value * eta + coefficients[j]
        derivative = derivative * eta + j * coefficients[j]
    end
    return value, derivative
end

function at_eta(iso, eta)
    q = 1.0 - eta
    z2 = eta * iso.s2s3

    # Algebraically identical to A.6 and A.26, with density-independent
    # moment ratios. This remains regular at eta = 0.
    ahs = 3.0 * iso.hsA * eta / q +
          iso.hsB * eta / q^2 +
          (iso.hsB - 1.0) * log1p(-eta)
    Zhs = eta / q +
          3.0 * iso.hsA * eta / q^2 +
          iso.hsB * eta^2 * (3.0 - eta) / q^3

    ahc = iso.mb * ahs
    Zhc = iso.mb * Zhs
    for i in eachindex(iso.x)
        halfd = iso.d[i] / 2.0
        gm1 = eta / q +
              halfd * 3.0 * z2 / q^2 +
              halfd^2 * 2.0 * z2^2 / q^3
        rhodg = eta / q^2 +
                halfd * (3.0 * z2 / q^2 + 6.0 * z2 * eta / q^3) +
                halfd^2 * (4.0 * z2^2 / q^3 + 6.0 * z2^2 * eta / q^4)
        chainweight = iso.x[i] * (iso.m[i] - 1.0)
        ahc -= chainweight * log1p(gm1)
        Zhc -= chainweight * rhodg / (1.0 + gm1)
    end

    denominator = 1.0 +
        iso.mb * (8.0 * eta - 2.0 * eta^2) / q^4 +
        (1.0 - iso.mb) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (q^2 * (2.0 - eta)^2)
    C1 = inv(denominator)
    C2 = -C1^2 * (
        iso.mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - iso.mb) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (q^3 * (2.0 - eta)^3)
    )
    I1, D1 = polynomial_pair(iso.ai, eta)
    I2, D2 = polynomial_pair(iso.bi, eta)

    rho = eta / iso.c
    number_density = rho * NUMBER_DENSITY_FACTOR
    adisp = -2.0 * pi * number_density * I1 * iso.e1 -
            pi * number_density * iso.mb * C1 * I2 * iso.e2
    Zdisp = -2.0 * pi * number_density * D1 * iso.e1 -
            pi * number_density * iso.mb *
            (C1 * D2 + C2 * eta * I2) * iso.e2
    a = ahc + adisp
    Z = 1.0 + Zhc + Zdisp
    return (a = a, Z = Z, eta = eta, rho = rho, P = rho * R * iso.T * Z)
end

function at_density(T, rho, x, p::Parameters)
    iso = make_isotherm(T, x, p)
    eta = rho * iso.c
    er = real(eta)
    isfinite(er) && 0.0 <= er < ETA_MAX ||
        throw(DomainError(er, "packing fraction must lie in [0, pi/(3sqrt(2)))"))
    return at_eta(iso, eta)
end

# All chemical derivatives are taken from A.4 and A.10 themselves.
# In particular, differentiating the explicit x in the chain term retains
# -(m_k-1)*log(g_kk), which is missing in the printed equation A.35.
function chemical_state(T, rho, x, p::Parameters)
    base = at_density(T, rho, x, p)
    n = length(x)
    if n == 1
        return merge(base, (mu = [base.a + base.Z - 1.0],))
    end
    ax = zeros(n)
    for k in 1:n
        xc = ComplexF64.(x)
        xc[k] += complex(0.0, COMPLEX_STEP)
        ax[k] = imag(at_density(T, rho, xc, p).a) / COMPLEX_STEP
    end
    correction = sum(x[i] * ax[i] for i in 1:n)
    mu = [base.a + base.Z - 1.0 + ax[i] - correction for i in 1:n]
    return merge(base, (mu = mu,))
end

# d(eta*Z)/deta = (dP/drho)/(R*T). Complex-step differentiation avoids
# subtractive cancellation when locating mechanically stable density branches.
function pressure_slope(iso, eta)
    ec = complex(eta, COMPLEX_STEP)
    return imag(ec * at_eta(iso, ec).Z) / COMPLEX_STEP
end