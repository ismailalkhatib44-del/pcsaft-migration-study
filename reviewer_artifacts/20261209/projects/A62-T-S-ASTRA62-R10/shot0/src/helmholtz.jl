# Gross and Sadowski (2001), Table 1. Each row corresponds to one power
# of the packing fraction, starting with power zero.
const A_COEFF = (
    (   0.9105631445,  -0.3084016918, -0.0906148351),
    (   0.6361281449,   0.1860531159,  0.4527842806),
    (   2.6861347891,  -2.5030047259,  0.5962700728),
    ( -26.547362491,   21.419793629,  -1.7241829131),
    (  97.759208784,  -65.255885330,  -4.1302112531),
    (-159.59154087,    83.318680481,  13.776631870),
    (  91.297774084,  -33.746922930,  -8.6728470368)
)

const B_COEFF = (
    (   0.7240946941,   -0.5755498075,   0.0976883116),
    (   2.2382791861,    0.6995095521,  -0.2557574982),
    (  -4.0025849485,    3.8925673390,  -9.1558561530),
    ( -21.003576815,   -17.215471648,   20.642075974),
    (  26.855641363,   192.67226447,   -38.804430052),
    ( 206.55133841,   -161.82646165,    93.626774077),
    (-355.60235612,   -165.20769346,   -29.666905585)
)

@inline function _coefficients(table, mbar)
    r1 = (mbar - 1.0) / mbar
    r2 = r1 * (mbar - 2.0) / mbar
    return ntuple(i -> table[i][1] + r1 * table[i][2] +
                       r2 * table[i][3], 7)
end

# Density-independent quantities for one isotherm and composition.
# Arithmetic is analytic in T and x so that directional complex steps
# can differentiate the same Helmholtz function used for real states.
function _mixture(T, x::Tuple, c::Parameters)
    n = length(x)
    d = ntuple(i -> c.sigma[i] *
                    (1.0 - 0.12 * exp(-3.0 * c.epsilon[i] / T)), n)
    w = ntuple(i -> x[i] * (c.m[i] - 1.0), n)

    mbar = zero(x[1])
    m1 = zero(x[1] * d[1])
    m2 = zero(m1)
    m3 = zero(m1)
    for i in 1:n
        xm = x[i] * c.m[i]
        mbar += xm
        m1 += xm * d[i]
        m2 += xm * d[i]^2
        m3 += xm * d[i]^3
    end

    # Equations A.12-A.15, with epsilon/k supplied in kelvin.
    s1 = zero(m1)
    s2 = zero(m1)
    for i in 1:n, j in 1:n
        sij = 0.5 * (c.sigma[i] + c.sigma[j])
        eij = sqrt(c.epsilon[i] * c.epsilon[j]) * (1.0 - c.kij[i, j]) / T
        weight = x[i] * x[j] * c.m[i] * c.m[j] * sij^3
        s1 += weight * eij
        s2 += weight * eij^2
    end

    fac = (pi / 6.0) * MOL_TO_NUMBER_A3 * m3
    u = m1 * m2 / m3
    v = m2^3 / m3^2
    h = ntuple(i -> 0.5 * d[i] * m2 / m3, n)
    a = _coefficients(A_COEFF, mbar)
    b = _coefficients(B_COEFF, mbar)

    # Substitution of number density = 6 eta / (pi m3) in A.10.
    D1 = -12.0 * s1 / m3
    D2 = -6.0 * mbar * s2 / m3
    return (mbar=mbar, m3=m3, fac=fac, u=u, v=v, w=w, h=h,
            a=a, b=b, D1=D1, D2=D2)
end

# Simultaneous Horner evaluation of a polynomial and its derivative.
@inline function _integral(coeff, eta)
    value = coeff[7]
    deriv = zero(eta * value)
    for i in 6:-1:1
        deriv = deriv * eta + value
        value = value * eta + coeff[i]
    end
    return value, deriv
end

# C1 is the reciprocal compressibility expression. C2 is dC1/deta.
@inline function _correction(m, e)
    s = 1.0 - e
    t = 2.0 - e
    f = e * (8.0 - 2.0 * e) / s^4
    g = e * (20.0 + e * (-27.0 + e * (12.0 - 2.0 * e))) / (s * t)^2
    c1 = inv(1.0 + m * f + (1.0 - m) * g)
    df = (8.0 + e * (20.0 - 4.0 * e)) / s^5
    dg = (40.0 + e * (-48.0 + e * (12.0 + 2.0 * e))) / (s * t)^3
    c2 = -c1^2 * (m * df + (1.0 - m) * dg)
    return c1, c2
end

@inline _lp(t::Real) = log1p(t)

# Real and imaginary parts of log(1+t), accurate even when real(t)
# is small compared with one. All arguments here have 1+real(t) > 0.
@inline function _lp(t::Complex)
    a = real(t)
    b = imag(t)
    s = 1.0 + a
    return complex(log1p(a) + 0.5 * log1p((b / s)^2), atan(b, s))
end

# Dimensionless residual molar Helmholtz energy Ares/(RT).
# The moment form removes the apparent zero-density singularities in A.6.
@inline function _helmholtz(q, e)
    s = 1.0 - e
    r = e / s
    logs = _lp(-e)
    ahc = 3.0 * q.u * r + q.v * r / s + (q.v - q.mbar) * logs

    # A.7 for like pairs gives g_ii = (1+t)(1+2t)/(1-eta).
    for i in eachindex(q.w)
        t = q.h[i] * r
        ahc -= q.w[i] * (_lp(t) + _lp(2.0 * t) - logs)
    end

    i1, _ = _integral(q.a, e)
    i2, _ = _integral(q.b, e)
    c1, _ = _correction(q.mbar, e)
    adisp = e * (q.D1 * i1 + q.D2 * c1 * i2)
    return ahc + adisp
end

# Analytic density derivative eta * dares/deta, equations A.22-A.31.
# This is Z-1, with the ideal contribution added by the caller.
@inline function _zres(q, e)
    s = 1.0 - e
    r = e / s
    zhc = q.mbar * r + 3.0 * q.u * r / s +
          q.v * r^2 * (3.0 - e) / s

    for i in eachindex(q.w)
        t = q.h[i] * r
        dlogg = r + (t / s) * (inv(1.0 + t) + 2.0 / (1.0 + 2.0 * t))
        zhc -= q.w[i] * dlogg
    end

    i1, di1 = _integral(q.a, e)
    i2, di2 = _integral(q.b, e)
    c1, c2 = _correction(q.mbar, e)
    zdisp = e * (q.D1 * (i1 + e * di1) +
                 q.D2 * (c1 * (i2 + e * di2) + e * c2 * i2))
    return zhc + zdisp
end

# The constrained binary composition derivative is the difference of
# the two unconstrained derivatives in A.33. Density is held fixed.
# Differentiating x_i*(m_i-1)*log(g_ii) includes the explicit x_i term
# identified in the Titan source's correction to the printed A.35.
function _composition_derivatives(T, x, c, rho)
    if length(x) == 1
        return 0.0, 0.0
    end
    h = COMPLEX_STEP
    xc = (complex(x[1], h), complex(x[2], -h))
    qc = _mixture(T, xc, c)
    e = rho * qc.fac
    ax = imag(_helmholtz(qc, e)) / h
    zx = imag(_zres(qc, e)) / h
    return ax, zx
end

@inline function _chemical_potentials(x, a, zr, ax)
    common = a + zr
    if length(x) == 1
        return (common,)
    end
    return (common + x[2] * ax, common - x[1] * ax)
end

# Derivative of the binary chemical-potential difference at fixed P,
# with respect to log(x1/x2). Used only by the equilibrium solver.
function _composition_factor(T, x, c, q, rho, zx, slope)
    scale = min(1.0, q.mbar / maximum(c.m),
                q.m3 / maximum(c.m[i] * c.sigma[i]^3 for i in eachindex(c.m)))
    h = 1.0e-5 * scale
    xp = (x[1] + h, x[2] - h)
    xm = (x[1] - h, x[2] + h)
    ap, _ = _composition_derivatives(T, xp, c, rho)
    am, _ = _composition_derivatives(T, xm, c, rho)
    axx = (ap - am) / (2.0 * h)
    return 1.0 + x[1] * x[2] * (axx - zx^2 / slope)
end