# Gross and Sadowski (2001), Table 1.
# Each row corresponds to a power of eta, starting with eta^0.
# Columns are a0, a1, a2, b0, b1, b2.
const UNIVERSAL = (
    (0.9105631445, -0.3084016918, -0.0906148351,
        0.7240946941, -0.5755498075, 0.0976883116),
    (0.6361281449, 0.1860531159, 0.4527842806,
        2.2382791861, 0.6995095521, -0.2557574982),
    (2.6861347891, -2.5030047259, 0.5962700728,
        -4.0025849485, 3.8925673390, -9.1558561530),
    (-26.547362491, 21.419793629, -1.7241829131,
        -21.003576815, -17.215471648, 20.642075974),
    (97.759208784, -65.255885330, -4.1302112531,
        26.855641363, 192.67226447, -38.804430052),
    (-159.59154087, 83.318680481, 13.776631870,
        206.55133841, -161.82646165, 93.626774077),
    (91.297774084, -33.746922930, -8.6728470368,
        -355.60235612, -165.20769346, -29.666905585)
)

function _series(mbar, offset)
    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    return ntuple(7) do i
        row = UNIVERSAL[i]
        row[offset] + f1 * row[offset + 1] + f2 * row[offset + 2]
    end
end

# Precompute all coefficients that remain fixed on an isotherm of
# fixed composition. This function also accepts complex perturbations
# of T or x for differentiation of the same Helmholtz expression.
function _coefficients(f::Fluid{N}, T, x) where {N}
    d = ntuple(i -> f.sigma[i] *
        (1 - 0.12 * exp(-3 * f.epsilon[i] / T)), N)
    xm = ntuple(i -> x[i] * f.m[i], N)

    mbar = sum(xm)
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    s3 = zero(T + x[1])
    for i in 1:N
        s1 += xm[i] * d[i]
        s2 += xm[i] * d[i]^2
        s3 += xm[i] * d[i]^3
    end

    # eta = v * molar density. The molecular length unit here is angstrom.
    v = (pi / 6) * NUMBER_FACTOR * s3
    h = 3 * s1 * s2 / (mbar * s3)
    q = s2^3 / (mbar * s3^2)

    contact = ntuple(i -> 0.5 * d[i] * s2 / s3, N)
    bond = ntuple(i -> x[i] * (f.m[i] - 1), N)

    # Full double sums of A.12 and A.13 with A.14 and A.15.
    mix1 = zero(T + x[1])
    mix2 = zero(T + x[1])
    for i in 1:N
        for j in 1:N
            sij = 0.5 * (f.sigma[i] + f.sigma[j])
            eij = i == j ? f.epsilon[i] :
                sqrt(f.epsilon[i] * f.epsilon[j]) * (1 - f.k12)
            reduced = eij / T
            weight = xm[i] * xm[j] * sij^3
            mix1 += weight * reduced
            mix2 += weight * reduced^2
        end
    end

    # The density prefactors in A.10 are expressed in terms of eta.
    d1 = 12 * mix1 / s3
    d2 = 6 * mbar * mix2 / s3
    a = _series(mbar, 1)
    b = _series(mbar, 4)
    return (v=v, m=mbar, h=h, q=q, contact=contact,
            bond=bond, d1=d1, d2=d2, a=a, b=b)
end

# Horner evaluation of a polynomial and its first derivative.
@inline function _polyder(coeff, eta)
    val = coeff[7] + zero(eta)
    der = zero(val)
    for i in 6:-1:1
        der = der * eta + val
        val = val * eta + coeff[i]
    end
    return val, der
end

# A.11 and A.31. C2 is the derivative of C1 with respect to eta.
@inline function _correction(m, eta)
    u = 1 - eta
    w = u * (2 - eta)
    a = eta * (8 - 2 * eta) / u^4
    b = eta * (20 + eta * (-27 + eta * (12 - 2 * eta))) / w^2
    c1 = 1 / (1 + m * a + (1 - m) * b)
    da = (8 + eta * (20 - 4 * eta)) / u^5
    db = (40 + eta * (-48 + eta * (12 + 2 * eta))) / w^3
    c2 = -c1^2 * (m * da + (1 - m) * db)
    return c1, c2
end

# log1p preserves the dilute limit. For a complex step the real part
# of the logarithm argument is strictly positive throughout the domain.
@inline _logplus(z::Real) = log1p(z)
@inline _logplus(z::Complex) = log(one(z) + z)

# Reduced residual Helmholtz energy, Ares/(nRT).
# The moment ratios remove all apparent divisions by zero as eta -> 0.
function _ares(c, eta)
    u = 1 - eta
    w = eta / u
    logu = _logplus(-eta)

    ahs = c.h * w + c.q * eta / u^2 + (c.q - 1) * logu
    ahc = c.m * ahs
    for i in 1:length(c.bond)
        t = c.contact[i] * w
        # A.7 for equal segment indices factors as
        # g_ii = (1+t)(1+2t)/(1-eta).
        logg = _logplus(t) + _logplus(2 * t) - logu
        ahc -= c.bond[i] * logg
    end

    i1, _ = _polyder(c.a, eta)
    i2, _ = _polyder(c.b, eta)
    c1, _ = _correction(c.m, eta)
    adisp = -eta * (c.d1 * i1 + c.d2 * c1 * i2)
    return ahc + adisp
end

# Analytic eta derivative of _ares multiplied by eta, A.22-A.31.
# This is the residual part of Z, so the ideal contribution is added
# exactly once by the pressure calculation.
@inline function _zres(c, eta)
    u = 1 - eta
    w = eta / u
    zhs = w + c.h * eta / u^2 +
        c.q * eta^2 * (3 - eta) / u^3
    zhc = c.m * zhs

    for i in 1:length(c.bond)
        t = c.contact[i] * w
        dlogg = w + (t / u) * (1 / (1 + t) + 2 / (1 + 2 * t))
        zhc -= c.bond[i] * dlogg
    end

    i1, di1 = _polyder(c.a, eta)
    i2, di2 = _polyder(c.b, eta)
    c1, c2 = _correction(c.m, eta)
    zdisp = -eta * (c.d1 * (i1 + eta * di1) +
        c.d2 * (c1 * (i2 + eta * di2) + eta * c2 * i2))
    return zhc + zdisp
end

@inline _scaled_pressure(c, eta) = eta * (1 + _zres(c, eta))

# Complex-step derivatives propagate through the complete energy,
# including the dependence of eta on diameters and composition.
# Neither operation below perturbs the molar density.
function _temperature_derivative(f, T, x, rho)
    tc = complex(T, T * CS_STEP)
    c = _coefficients(f, tc, x)
    return imag(_ares(c, c.v * rho)) / CS_STEP
end

# On the binary simplex this is da/dx1 - da/dx2. It is sufficient
# for both chemical potentials in A.33, including infinite dilution.
function _composition_derivative(f::Fluid{1}, T, x, rho)
    return 0.0
end

function _composition_derivative(f::Fluid{2}, T, x, rho)
    xc = (complex(x[1], CS_STEP), complex(x[2], -CS_STEP))
    c = _coefficients(f, T, xc)
    return imag(_ares(c, c.v * rho)) / CS_STEP
end