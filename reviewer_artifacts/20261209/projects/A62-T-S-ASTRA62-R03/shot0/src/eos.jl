# Gross and Sadowski (2001), Table 1.
# Each row contains the three coefficients for one power of eta.
const A_TABLE = (
    (  0.9105631445,  -0.3084016918,  -0.0906148351),
    (  0.6361281449,   0.1860531159,   0.4527842806),
    (  2.6861347891,  -2.5030047259,   0.5962700728),
    (-26.547362491,   21.419793629,   -1.7241829131),
    ( 97.759208784,  -65.255885330,   -4.1302112531),
    (-159.59154087,   83.318680481,   13.776631870),
    ( 91.297774084,  -33.746922930,   -8.6728470368)
)

const B_TABLE = (
    (  0.7240946941,  -0.5755498075,   0.0976883116),
    (  2.2382791861,   0.6995095521,  -0.2557574982),
    ( -4.0025849485,   3.8925673390,  -9.1558561530),
    (-21.003576815,  -17.215471648,   20.642075974),
    ( 26.855641363,  192.67226447,   -38.804430052),
    (206.55133841,  -161.82646165,    93.626774077),
    (-355.60235612, -165.20769346,   -29.666905585)
)

function _coefficients(table, mbar)
    f = (mbar - 1.0) / mbar
    g = f * (mbar - 2.0) / mbar
    return ntuple(i -> table[i][1] + f * table[i][2] +
                       g * table[i][3], 7)
end

# Prepare all density-independent quantities for an isotherm.
# Analytic arithmetic also permits complex-step differentiation.
function _curve(model::Model, T, x)
    m = model.m
    sigma = model.sigma
    epsilon = model.epsilon
    n = length(m)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]

    mbar = zero(T * x[1])
    s1 = zero(mbar)
    s2 = zero(mbar)
    s3 = zero(mbar)
    for i in 1:n
        w = x[i] * m[i]
        mbar += w
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end

    # A.12-A.15, including both orders of unlike pairs.
    pair1 = zero(mbar)
    pair2 = zero(mbar)
    for i in 1:n
        for j in 1:n
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilon[i] * epsilon[j]) *
                  (1.0 - model.kij[i, j]) / T
            weight = x[i] * x[j] * m[i] * m[j] * sij^3
            pair1 += weight * eij
            pair2 += weight * eij^2
        end
    end

    # Moment ratios remove removable singularities at zero density.
    shape1 = 3.0 * s1 * s2 / s3
    shape2 = s2^3 / s3^2
    contact = [0.5 * d[i] * s2 / s3 for i in 1:n]
    chain = [x[i] * (m[i] - 1.0) for i in 1:n]
    scale = (pi / 6.0) * NUMBER_FACTOR * s3
    disp1 = 12.0 * pair1 / s3
    disp2 = 6.0 * mbar * pair2 / s3
    return (mbar=mbar, scale=scale, shape1=shape1, shape2=shape2,
            contact=contact, chain=chain, disp1=disp1, disp2=disp2,
            acoef=_coefficients(A_TABLE, mbar),
            bcoef=_coefficients(B_TABLE, mbar))
end

# Horner evaluation of I and d(eta*I)/deta, A.16-A.19 and A.29-A.30.
@inline function _integral(coeff, eta)
    val = coeff[7] + zero(eta)
    der = 7.0 * coeff[7] + zero(eta)
    for j in 6:-1:1
        val = val * eta + coeff[j]
        der = der * eta + j * coeff[j]
    end
    return val, der
end

# Inverse reference compressibility and its packing-fraction derivative.
@inline function _compressibility(mbar, eta)
    q = 1.0 - eta
    w = 2.0 - eta
    f = (8.0 * eta - 2.0 * eta^2) / q^4
    g = eta * (20.0 + eta * (-27.0 + eta * (12.0 - 2.0 * eta))) /
        (q * w)^2
    c1 = inv(1.0 + mbar * f + (1.0 - mbar) * g)
    df = (8.0 + 20.0 * eta - 4.0 * eta^2) / q^5
    dg = (40.0 - 48.0 * eta + 12.0 * eta^2 + 2.0 * eta^3) /
         (q * w)^3
    c2 = -c1^2 * (mbar * df + (1.0 - mbar) * dg)
    return c1, c2
end

@inline _logp(x::Real) = log1p(x)
@inline _logp(x::Complex) = log(one(x) + x)

# Reduced residual Helmholtz energy, A.3-A.19.
# u = eta/(1-eta), t_i = d_i*S2/(2*S3).
# The diagonal contact value factors as
# g_ii = (1+u)*(1+t_i*u)*(1+2*t_i*u).
function _energy(c, eta)
    u = eta / (1.0 - eta)
    logq = _logp(-eta)
    hc = c.shape1 * u + c.shape2 * u * (1.0 + u) +
         (c.shape2 - c.mbar) * logq
    for i in eachindex(c.chain)
        v = c.contact[i] * u
        logg = -logq + _logp(v) + _logp(2.0 * v)
        hc -= c.chain[i] * logg
    end
    i1, _ = _integral(c.acoef, eta)
    i2, _ = _integral(c.bcoef, eta)
    c1, _ = _compressibility(c.mbar, eta)
    disp = -eta * (c.disp1 * i1 + c.disp2 * c1 * i2)
    return hc + disp
end

# Total compressibility factor, A.22-A.31.
# This is the analytic density derivative of _energy, including the
# derivative of every diagonal contact value.
function _z(c, eta)
    u = eta / (1.0 - eta)
    hc = c.mbar * u + c.shape1 * u * (1.0 + u) +
         c.shape2 * u^2 * (3.0 + 2.0 * u)
    for i in eachindex(c.chain)
        v = c.contact[i] * u
        dlogg = u + (1.0 + u) *
                (v / (1.0 + v) + 2.0 * v / (1.0 + 2.0 * v))
        hc -= c.chain[i] * dlogg
    end
    _, di1 = _integral(c.acoef, eta)
    i2, di2 = _integral(c.bcoef, eta)
    c1, c2 = _compressibility(c.mbar, eta)
    disp = -eta * (c.disp1 * di1 +
                   c.disp2 * (c1 * di2 + eta * c2 * i2))
    return 1.0 + hc + disp
end

# d(P/RT)/d(rho_molar) at constant T and composition.
@inline function _slope(c, eta::Real)
    e = complex(eta, CS_STEP)
    return imag(e * _z(c, e)) / CS_STEP
end

# For a binary, the only required composition direction is (1,-1).
# At constant molar density, eta itself changes with composition.
# Differentiating the complete A.4 includes the explicit derivative of
# x_i*(m_i-1)*log(g_ii), omitted in the printed A.35.
function _composition_derivatives(model, T, x, rho)
    xc = (complex(x[1], CS_STEP), complex(x[2], -CS_STEP))
    c = _curve(model, T, xc)
    e = c.scale * rho
    ax = imag(_energy(c, e)) / CS_STEP
    zx = imag(_z(c, e)) / CS_STEP
    return ax, zx
end

# A.33 after projection onto the normalized composition simplex.
function _chemical_potentials(a, z, ax, x)
    base = a + (z - 1.0)
    if length(x) == 1
        return [base]
    end
    return [base + x[2] * ax, base - x[1] * ax]
end