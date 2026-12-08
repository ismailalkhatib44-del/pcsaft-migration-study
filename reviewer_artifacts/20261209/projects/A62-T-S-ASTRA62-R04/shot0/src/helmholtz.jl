# Gross and Sadowski (2001), Table 1.
# Rows correspond to increasing powers of packing fraction.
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
    f = (mbar - 1.0) / mbar
    g = f * (mbar - 2.0) / mbar
    return ntuple(i -> table[i][1] + f * table[i][2] +
                       g * table[i][3], 7)
end

# Temperature and composition may be complex for differentiation.
# All packing-fraction independent quantities are assembled once per mixture.
function _prepare(model::Model, T, x)
    a = model.first
    b = model.second
    x1, x2 = x
    w1 = x1 * a.m
    w2 = x2 * b.m
    mbar = w1 + w2

    d1 = a.sigma * (1.0 - 0.12 * exp(-3.0 * a.epsilon / T))
    d2 = b.sigma * (1.0 - 0.12 * exp(-3.0 * b.epsilon / T))

    s1 = w1 * d1 + w2 * d2
    s2 = w1 * d1^2 + w2 * d2^2
    s3 = w1 * d1^3 + w2 * d2^3
    ratio = s2 / s3

    # Lorentz-Berthelot mixing, with the interaction correction outside sqrt.
    sigma12 = 0.5 * (a.sigma + b.sigma)
    e11 = a.epsilon / T
    e22 = b.epsilon / T
    e12 = sqrt(a.epsilon * b.epsilon) * (1.0 - model.k) / T
    v11 = w1^2 * a.sigma^3
    v22 = w2^2 * b.sigma^3
    v12 = 2.0 * w1 * w2 * sigma12^3
    mix1 = v11 * e11 + v12 * e12 + v22 * e22
    mix2 = v11 * e11^2 + v12 * e12^2 + v22 * e22^2

    # With eta = q*rho, rho is mol/m^3. Factors 12 and 6 follow
    # from the conversion of molecular number density to eta in A.10.
    return (q=PACK_FACTOR * s3,
            mbar=mbar,
            L=3.0 * s1 * ratio,
            W=s2 * ratio^2,
            t1=0.5 * d1 * ratio,
            t2=0.5 * d2 * ratio,
            bond1=x1 * (a.m - 1.0),
            bond2=x2 * (b.m - 1.0),
            D1=12.0 * mix1 / s3,
            D2=6.0 * mbar * mix2 / s3,
            ca=_coefficients(A_COEFF, mbar),
            cb=_coefficients(B_COEFF, mbar))
end

@inline function _poly(c, e)
    value = c[7]
    for i in 6:-1:1
        value = value * e + c[i]
    end
    return value
end

# d(eta*I)/deta, Eqs. A.29 and A.30.
@inline function _weighted_poly(c, e)
    value = 7.0 * c[7]
    for i in 6:-1:1
        value = value * e + i * c[i]
    end
    return value
end

@inline function _c1(m, e)
    f = 1.0 - e
    b = f * (2.0 - e)
    u = e * (8.0 - 2.0 * e) / f^4
    v = e * (20.0 + e * (-27.0 + e * (12.0 - 2.0 * e))) / b^2
    return inv(1.0 + m * u + (1.0 - m) * v)
end

@inline function _c2(m, e, c1)
    f = 1.0 - e
    b = f * (2.0 - e)
    du = (8.0 + e * (20.0 - 4.0 * e)) / f^5
    dv = (40.0 + e * (-48.0 + e * (12.0 + 2.0 * e))) / b^3
    return -c1^2 * (m * du + (1.0 - m) * dv)
end

@inline _lp(z::Real) = log1p(z)
@inline _lp(z::Complex) = log(1.0 + z)

# For an identical-segment contact, A.7 factorizes as
# g_ii = (1+t)*(1+2t)/(1-eta), t = d_i*zeta2/(2*(1-eta)).
@inline function _log_contact(t, logfree)
    return _lp(t) + _lp(2.0 * t) - logfree
end

@inline function _contact_slope(t, u, h)
    return u + h * (t / (1.0 + t) + 2.0 * t / (1.0 + 2.0 * t))
end

# Reduced residual Helmholtz energy Ares/(RT).
# Cancellation of common density factors in A.6 also gives the dilute limit.
@inline function _ares(s, e)
    h = inv(1.0 - e)
    u = e * h
    logfree = _lp(-e)
    hs = s.L * u + s.W * u * h + (s.W - s.mbar) * logfree
    hc = hs - s.bond1 * _log_contact(s.t1 * u, logfree) -
              s.bond2 * _log_contact(s.t2 * u, logfree)
    I1 = _poly(s.ca, e)
    I2 = _poly(s.cb, e)
    disp = -e * (s.D1 * I1 + s.D2 * _c1(s.mbar, e) * I2)
    return hc + disp
end

# Analytical eta*d(ares)/deta. The ideal-gas contribution is added by callers.
@inline function _zres(s, e)
    h = inv(1.0 - e)
    u = e * h
    hs = s.mbar * u + s.L * u * h + s.W * u^2 * (3.0 + 2.0 * u)
    hc = hs - s.bond1 * _contact_slope(s.t1 * u, u, h) -
              s.bond2 * _contact_slope(s.t2 * u, u, h)

    c = _c1(s.mbar, e)
    dc = _c2(s.mbar, e, c)
    J1 = _weighted_poly(s.ca, e)
    J2 = _weighted_poly(s.cb, e)
    I2 = _poly(s.cb, e)
    disp = -e * (s.D1 * J1 + s.D2 * (c * J2 + dc * e * I2))
    return hc + disp
end

# Along the binary composition simplex, dx2 = -dx1. The derivative
# is the difference of the two unconstrained partial derivatives in A.33.
# The molar density is held fixed, so eta changes with composition.
function _composition_derivatives(model, T, x, rho)
    xc = (complex(x[1], CS_STEP), complex(x[2], -CS_STEP))
    sc = _prepare(model, T, xc)
    ec = rho * sc.q
    delta = imag(_ares(sc, ec)) / CS_STEP
    zx = imag(_zres(sc, ec)) / CS_STEP
    return delta, zx
end

# Dimensionless isothermal stiffness, (dP/drho)_T/(RT).
@inline function _stiffness(s, eta)
    ec = complex(eta, CS_STEP)
    return imag(ec * (1.0 + _zres(s, ec))) / CS_STEP
end