# Gross and Sadowski (2001), Table 1.
# Each row corresponds to one power of packing fraction, starting at zero.
const A_COEFF = (
    (   0.9105631445,  -0.3084016918,  -0.0906148351),
    (   0.6361281449,   0.1860531159,   0.4527842806),
    (   2.6861347891,  -2.5030047259,   0.5962700728),
    ( -26.547362491,   21.419793629,   -1.7241829131),
    (  97.759208784,  -65.255885330,   -4.1302112531),
    (-159.59154087,    83.318680481,   13.776631870),
    (  91.297774084,  -33.746922930,   -8.6728470368)
)

const B_COEFF = (
    (   0.7240946941,  -0.5755498075,   0.0976883116),
    (   2.2382791861,   0.6995095521,  -0.2557574982),
    (  -4.0025849485,   3.8925673390,  -9.1558561530),
    ( -21.003576815,  -17.215471648,   20.642075974),
    (  26.855641363,  192.67226447,   -38.804430052),
    ( 206.55133841,  -161.82646165,    93.626774077),
    (-355.60235612,  -165.20769346,   -29.666905585)
)

@inline function _coefficients(table, mbar)
    r = (mbar - 1.0) / mbar
    s = r * (mbar - 2.0) / mbar
    return ntuple(i -> table[i][1] + r * table[i][2] +
                       s * table[i][3], 7)
end

# Mixture properties at constant T and x. The kernel also accepts a
# complex perturbation of either T or composition for differentiation.
function _mix(f::Fluid, T, x)
    m1, m2 = f.m
    s1, s2 = f.sigma
    E1, E2 = f.energy
    x1, x2 = x

    d1 = s1 * (1.0 - 0.12 * exp(-3.0 * E1 / T))
    d2 = s2 * (1.0 - 0.12 * exp(-3.0 * E2 / T))
    w1 = x1 * m1
    w2 = x2 * m2
    mbar = w1 + w2

    # S_n = sum_i x_i m_i d_i^n, before multiplication by pi*rho/6.
    S1 = w1 * d1 + w2 * d2
    S2 = w1 * d1^2 + w2 * d2^2
    S3 = w1 * d1^3 + w2 * d2^3

    # eta = b * rho_mol_m3
    b = (pi / 6.0) * NUMBER_DENSITY_FACTOR * S3

    # Density-independent ratios used to avoid division by tiny zeta_n.
    cross = (S1 * S2) / (mbar * S3)
    cubic = S2^3 / (mbar * S3^2)
    q1 = 0.5 * d1 * S2 / S3
    q2 = 0.5 * d2 * S2 / S3

    # Lorentz-Berthelot combining rules, A.12 through A.15.
    s12 = 0.5 * (s1 + s2)
    E12 = sqrt(E1 * E2) * (1.0 - f.k)
    t11 = E1 / T
    t12 = E12 / T
    t22 = E2 / T
    v11 = w1^2 * s1^3
    v12 = 2.0 * w1 * w2 * s12^3
    v22 = w2^2 * s2^3
    D1 = v11 * t11 + v12 * t12 + v22 * t22
    D2 = v11 * t11^2 + v12 * t12^2 + v22 * t22^2

    return (b=b, m=mbar, cross=cross, cubic=cubic,
            q1=q1, q2=q2,
            chain1=x1 * (m1 - 1.0),
            chain2=x2 * (m2 - 1.0),
            disp1=12.0 * D1 / S3,
            disp2=6.0 * mbar * D2 / S3,
            a=_coefficients(A_COEFF, mbar),
            B=_coefficients(B_COEFF, mbar))
end

@inline function _poly(co, e)
    v = co[7] + zero(e)
    for i in 6:-1:1
        v = v * e + co[i]
    end
    return v
end

# Simultaneous Horner evaluation of a polynomial and its derivative.
@inline function _poly_derivative(co, e)
    v = co[7] + zero(e)
    dv = zero(v)
    for i in 6:-1:1
        dv = dv * e + v
        v = v * e + co[i]
    end
    return v, dv
end

# The reciprocal is required in the second-order dispersion term.
@inline function _C1(m, e)
    u = 1.0 - e
    v = 2.0 - e
    a = e * (8.0 - 2.0 * e) / u^4
    b = e * (20.0 + e * (-27.0 + e * (12.0 - 2.0 * e))) / (u * v)^2
    return inv(1.0 + m * a + (1.0 - m) * b)
end

@inline function _C2(m, e, C1)
    u = 1.0 - e
    v = 2.0 - e
    da = (8.0 + e * (20.0 - 4.0 * e)) / u^5
    db = (40.0 + e * (-48.0 + e * (12.0 + 2.0 * e))) / (u * v)^3
    return -C1^2 * (m * da + (1.0 - m) * db)
end

@inline _logone(x::Real) = log1p(x)
@inline _logone(x::Complex) = log(1.0 + x)

# A.7 with i=j factors into (1+q)(1+2q)/(1-eta).
@inline function _logcontact(q, logu)
    return _logone(q) + _logone(2.0 * q) - logu
end

# Reduced residual Helmholtz energy, A.3 through A.19.
@inline function _ares(c, e)
    u = 1.0 - e
    r = e / u
    logu = _logone(-e)
    ahs = 3.0 * c.cross * r + c.cubic * r / u +
          (c.cubic - 1.0) * logu

    ahc = c.m * ahs -
          c.chain1 * _logcontact(c.q1 * r, logu) -
          c.chain2 * _logcontact(c.q2 * r, logu)

    I1 = _poly(c.a, e)
    I2 = _poly(c.B, e)
    adisp = -e * (c.disp1 * I1 + c.disp2 * _C1(c.m, e) * I2)
    return ahc + adisp
end

# eta times the derivative of log(g_ii) with respect to eta.
@inline function _contact_z(q, r, u)
    return r + (q / (1.0 + q) + 2.0 * q / (1.0 + 2.0 * q)) / u
end

# Analytic density derivative of _ares, equivalent to A.24 through A.31.
@inline function _zres(c, e)
    u = 1.0 - e
    r = e / u
    zhs = r + 3.0 * c.cross * r / u +
          c.cubic * r^2 * (3.0 - e) / u
    zhc = c.m * zhs -
          c.chain1 * _contact_z(c.q1 * r, r, u) -
          c.chain2 * _contact_z(c.q2 * r, r, u)

    I1, dI1 = _poly_derivative(c.a, e)
    I2, dI2 = _poly_derivative(c.B, e)
    C1 = _C1(c.m, e)
    C2 = _C2(c.m, e, C1)
    zd = -e * (c.disp1 * (I1 + e * dI1) +
               c.disp2 * (C1 * (I2 + e * dI2) + e * C2 * I2))
    return zhc + zd
end

# Tangential composition differentiation at constant molar density.
# For a binary mixture this gives da/dx1 - da/dx2, which is precisely
# the difference required by the projection in A.33.
function _composition_mix(f, T, x)
    if f.n == 1
        return nothing
    end
    xc = (complex(x[1], CS_STEP), complex(x[2], -CS_STEP))
    return _mix(f, T, xc)
end

@inline function _chemical(c, cx, x, e, zr)
    common = _ares(c, e) + zr
    if cx === nothing
        return (common, common)
    end
    rho = e / c.b
    da = imag(_ares(cx, rho * cx.b)) / CS_STEP
    return (common + x[2] * da, common - x[1] * da)
end