# Non-associating PC-SAFT, Gross and Sadowski (2001), Table 1.
# Each row contains the three coefficients for one power of eta.
const ATABLE = (
    (  0.9105631445,  -0.3084016918, -0.0906148351),
    (  0.6361281449,   0.1860531159,  0.4527842806),
    (  2.6861347891,  -2.5030047259,  0.5962700728),
    (-26.547362491,   21.419793629,  -1.7241829131),
    ( 97.759208784,  -65.255885330,  -4.1302112531),
    (-159.59154087,  83.318680481,  13.776631870),
    ( 91.297774084,  -33.746922930,  -8.6728470368)
)

const BTABLE = (
    (   0.7240946941,   -0.5755498075,   0.0976883116),
    (   2.2382791861,    0.6995095521,  -0.2557574982),
    (  -4.0025849485,    3.8925673390,  -9.1558561530),
    ( -21.003576815,   -17.215471648,   20.642075974),
    (  26.855641363,   192.67226447,   -38.804430052),
    ( 206.55133841,   -161.82646165,    93.626774077),
    (-355.60235612,   -165.20769346,   -29.666905585)
)

function _number(value, label)
    value isa Real || throw(ArgumentError("$label must be a real number"))
    v = Float64(value)
    isfinite(v) || throw(ArgumentError("$label must be finite"))
    return v
end

function _positive(value, label)
    v = _number(value, label)
    v > 0.0 || throw(ArgumentError("$label must be positive"))
    return v
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    return Tuple(_number(z, label) for z in v)
end

function _positive_vector(v, label, n)
    a = _vector(v, label)
    length(a) == n ||
        throw(DimensionMismatch("$label must contain $n entries"))
    all(z -> z > 0.0, a) ||
        throw(ArgumentError("$label entries must be positive"))
    return a
end

function _inputs(x, m, sigma_A, epsilon_K, kij)
    fractions = _vector(x, "x")
    n = length(fractions)
    n in (1, 2) ||
        throw(DimensionMismatch("PC-SAFT requires one or two components"))
    all(z -> 0.0 <= z <= 1.0, fractions) ||
        throw(ArgumentError("Mole fractions must lie in [0, 1]"))
    total = sum(fractions)
    abs(total - 1.0) <= 1.0e-9 ||
        throw(ArgumentError("Mole fractions must sum to one"))
    fractions = map(z -> z / total, fractions)

    segments = _positive_vector(m, "m", n)
    diameters = _positive_vector(sigma_A, "sigma_A", n)
    energies = _positive_vector(epsilon_K, "epsilon_K", n)

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a symmetric matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have dimensions ($n, $n)"))
    for i in 1:n
        abs(_number(kij[i, i], "kij diagonal")) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end
    k = 0.0
    if n == 2
        k12 = _number(kij[1, 2], "kij")
        k21 = _number(kij[2, 1], "kij")
        isapprox(k12, k21; atol=1.0e-12, rtol=1.0e-12) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5 * (k12 + k21)
    end

    params = (m=segments, sigma=diameters, epsilon=energies, k=k)
    return fractions, params
end

# The isotherm coefficients are independent of density. Complex arguments
# are supported for differentiating at fixed molar density.
function _mix(T, x, p)
    d = map((s, e) -> s * (1.0 - 0.12 * exp(-3.0 * e / T)),
            p.sigma, p.epsilon)
    w = map(*, x, p.m)
    mbar = sum(w)
    s1 = zero(w[1] * d[1])
    s2 = zero(s1)
    s3 = zero(s1)
    for i in eachindex(x)
        s1 += w[i] * d[i]
        s2 += w[i] * d[i]^2
        s3 += w[i] * d[i]^3
    end

    # s_n = sum(x_i m_i d_i^n). Ratios remove singularities in the
    # hard-sphere free energy at vanishing density.
    volume = (pi / 6.0) * MOL_TO_NUMBER * s3
    h1 = s1 * s2 / (mbar * s3)
    h2 = s2^3 / (mbar * s3^2)
    contact = map(di -> 0.5 * di * s2 / s3, d)
    bonds = map((xi, mi) -> xi * (mi - 1.0), x, p.m)

    # A.12-A.15. Diameters are in angstrom and energies are in kelvin.
    pair1 = zero(s3)
    pair2 = zero(s3)
    for i in eachindex(x), j in eachindex(x)
        sigmaij = 0.5 * (p.sigma[i] + p.sigma[j])
        epsilonij = i == j ? p.epsilon[i] :
            sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.k)
        reduced_energy = epsilonij / T
        weight = w[i] * w[j] * sigmaij^3
        pair1 += weight * reduced_energy
        pair2 += weight * reduced_energy^2
    end

    f = (mbar - 1.0) / mbar
    g = f * (mbar - 2.0) / mbar
    a = map(row -> row[1] + f * row[2] + g * row[3], ATABLE)
    b = map(row -> row[1] + f * row[2] + g * row[3], BTABLE)

    return (mbar=mbar, volume=volume, h1=h1, h2=h2,
            contact=contact, bonds=bonds,
            dispersion1=12.0 * pair1 / s3,
            dispersion2=6.0 * mbar * pair2 / s3,
            a=a, b=b)
end

# Evaluate I and d(eta I)/deta together by Horner's rule.
@inline function _integral(coeff, eta)
    value = coeff[7]
    derivative = 7.0 * coeff[7]
    for j in 6:-1:1
        value = value * eta + coeff[j]
        derivative = derivative * eta + j * coeff[j]
    end
    return value, derivative
end

# A.11 and A.31, including the reciprocal in C1.
@inline function _correction(mbar, eta)
    u = 1.0 - eta
    v = 2.0 - eta
    a = eta * (8.0 - 2.0 * eta) / u^4
    b = eta * (20.0 + eta * (-27.0 + eta * (12.0 - 2.0 * eta))) /
        (u * v)^2
    c1 = 1.0 / (1.0 + mbar * a + (1.0 - mbar) * b)
    da = (8.0 + eta * (20.0 - 4.0 * eta)) / u^5
    db = (40.0 + eta * (-48.0 + eta * (12.0 + 2.0 * eta))) /
         (u * v)^3
    c2 = -c1^2 * (mbar * da + (1.0 - mbar) * db)
    return c1, c2
end

@inline _logone(z::Real) = log1p(z)
@inline _logone(z::Complex) = log(1.0 + z)

# Dimensionless residual Helmholtz energy, Ares/(nRT).
# The contact function in A.7 factors into
# g_ii = (1+t_i)(1+2t_i)/(1-eta).
function _helmholtz(c, eta)
    invu = 1.0 / (1.0 - eta)
    r = eta * invu
    logu = _logone(-eta)
    ahs = 3.0 * c.h1 * r + c.h2 * r * invu +
          (c.h2 - 1.0) * logu
    ahc = c.mbar * ahs
    for i in eachindex(c.bonds)
        t = c.contact[i] * r
        logg = _logone(t) + _logone(2.0 * t) - logu
        ahc -= c.bonds[i] * logg
    end
    i1, _ = _integral(c.a, eta)
    i2, _ = _integral(c.b, eta)
    c1, _ = _correction(c.mbar, eta)
    adisp = -eta * (c.dispersion1 * i1 + c.dispersion2 * c1 * i2)
    return ahc + adisp
end

# Analytical density derivative, eta * dares/deta = Z - 1.
function _zres(c, eta)
    invu = 1.0 / (1.0 - eta)
    r = eta * invu
    zhs = r + 3.0 * c.h1 * r * invu +
          c.h2 * r^2 * (3.0 - eta) * invu
    zhc = c.mbar * zhs
    for i in eachindex(c.bonds)
        t = c.contact[i] * r
        dlogg = r + invu * (t / (1.0 + t) + 2.0 * t / (1.0 + 2.0 * t))
        zhc -= c.bonds[i] * dlogg
    end
    _, j1 = _integral(c.a, eta)
    i2, j2 = _integral(c.b, eta)
    c1, c2 = _correction(c.mbar, eta)
    zdisp = -eta * (c.dispersion1 * j1 +
                    c.dispersion2 * (c1 * j2 + c2 * eta * i2))
    return zhc + zdisp
end

@inline _eta_pressure(c, eta) = eta * (1.0 + _zres(c, eta))

# Dimensionless isothermal stiffness (dP/drho)_T / (RT).
@inline function _stiffness(c, eta)
    return imag(_eta_pressure(c, complex(eta, CS_STEP))) / CS_STEP
end

# The composition direction changes x1 and x2 by equal and opposite
# amounts. Its derivative is the difference of independent partials.
function _composition_mix(T, x, p)
    return _mix(T, (complex(x[1], CS_STEP), complex(x[2], -CS_STEP)), p)
end

function _composition_derivatives(cx, rho)
    eta = rho * cx.volume
    ax = imag(_helmholtz(cx, eta)) / CS_STEP
    zx = imag(_zres(cx, eta)) / CS_STEP
    return ax, zx
end

function _temperature_term(T, rho, x, p)
    ct = _mix(complex(T, T * CS_STEP), x, p)
    return imag(_helmholtz(ct, rho * ct.volume)) / CS_STEP
end