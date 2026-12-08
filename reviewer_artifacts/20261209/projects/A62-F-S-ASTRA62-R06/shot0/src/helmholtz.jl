# Gross and Sadowski (2001), Table 1. Index 1 denotes eta^0.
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

@inline function _coefficients(m, p, q, r)
    u = (m - 1) / m
    v = u * (m - 2) / m
    return ntuple(i -> p[i] + u * q[i] + v * r[i], 7)
end

# Moments M_n = sum_i x_i m_i d_i^n. Factoring out number density
# from the moments removes 0/0 singularities in the dilute limit.
# The kernel also accepts infinitesimal complex perturbations of T and x.
function _mix(c::Model, t, x)
    d1 = c.sigma[1] * (1 - 0.12 * exp(-3 * c.energy[1] / t))
    d2 = c.sigma[2] * (1 - 0.12 * exp(-3 * c.energy[2] / t))
    w1 = x[1] * c.m[1]
    w2 = x[2] * c.m[2]
    m = w1 + w2
    M1 = w1 * d1 + w2 * d2
    M2 = w1 * d1^2 + w2 * d2^2
    M3 = w1 * d1^3 + w2 * d2^3
    scale = PACK * M3

    # Pair volumes include the multiplicity of the unlike interaction.
    v11 = x[1]^2 * c.pair_volume[1]
    v12 = x[1] * x[2] * c.pair_volume[2]
    v22 = x[2]^2 * c.pair_volume[3]
    e11 = c.energy[1] / t
    e12 = c.cross_energy / t
    e22 = c.energy[2] / t
    S1 = v11 * e11 + v12 * e12 + v22 * e22
    S2 = v11 * e11^2 + v12 * e12^2 + v22 * e22^2

    return (scale=scale, m=m,
            h1=3 * M1 * M2 / (m * M3),
            h2=M2^3 / (m * M3^2),
            g1=d1 * M2 / (2 * M3),
            g2=d2 * M2 / (2 * M3),
            b1=x[1] * (c.m[1] - 1),
            b2=x[2] * (c.m[2] - 1),
            q1=12 * S1 / M3,
            q2=6 * m * S2 / M3,
            ac=_coefficients(m, A0, A1, A2),
            bc=_coefficients(m, B0, B1, B2))
end

# Simultaneous Horner evaluation of I and d(eta*I)/deta.
@inline function _poly(a, eta)
    v = a[7]
    d = 7 * a[7]
    for j in 6:-1:1
        v = v * eta + a[j]
        d = d * eta + j * a[j]
    end
    return v, d
end

# Appendix A.11 and A.31.
@inline function _compressibility(m, e)
    u = 1 - e
    v = u * (2 - e)
    f = e * (8 - 2 * e) / u^4
    g = e * (20 + e * (-27 + e * (12 - 2 * e))) / v^2
    C = 1 / (1 + m * f + (1 - m) * g)
    df = (8 + e * (20 - 4 * e)) / u^5
    dg = (40 + e * (-48 + e * (12 + 2 * e))) / v^3
    Cp = -C^2 * (m * df + (1 - m) * dg)
    return C, Cp
end

@inline _logone(x::Real) = log1p(x)
@inline _logone(x::Complex) = log(1 + x)

# At contact, g_ii = (1+t)(1+2t)/(1-eta).
@inline function _logcontact(t, logu)
    return _logone(t) + _logone(2 * t) - logu
end

@inline function _contact_z(t, e, u)
    return (e + t / (1 + t) + 2 * t / (1 + 2 * t)) / u
end

# Reduced residual molar Helmholtz energy Ares/(RT), A.3-A.19.
@inline function _helm(s, e)
    u = 1 - e
    v = e / u
    logu = _logone(-e)
    ahs = s.h1 * v + s.h2 * v / u + (s.h2 - 1) * logu
    ahc = s.m * ahs - s.b1 * _logcontact(s.g1 * v, logu) -
          s.b2 * _logcontact(s.g2 * v, logu)
    I1, _ = _poly(s.ac, e)
    I2, _ = _poly(s.bc, e)
    C, _ = _compressibility(s.m, e)
    return ahc - e * (s.q1 * I1 + s.q2 * C * I2)
end

# Analytic eta derivative, Z-1 = eta * dares/deta.
@inline function _zr(s, e)
    u = 1 - e
    v = e / u
    zhs = v + s.h1 * v / u + s.h2 * v^2 * (3 - e) / u
    zhc = s.m * zhs - s.b1 * _contact_z(s.g1 * v, e, u) -
          s.b2 * _contact_z(s.g2 * v, e, u)
    _, D1 = _poly(s.ac, e)
    I2, D2 = _poly(s.bc, e)
    C, Cp = _compressibility(s.m, e)
    return zhc - e * (s.q1 * D1 + s.q2 * (C * D2 + Cp * e * I2))
end

@inline _redp(s, e) = e * (1 + _zr(s, e))

# Complex-step differentiation avoids subtraction of nearby free energies.
# Density is held fixed, so eta changes with temperature and composition.
function _temperature_derivative(c, t, x, rho)
    st = _mix(c, complex(t, CS_STEP * t), x)
    return imag(_helm(st, rho * st.scale)) / CS_STEP
end

@inline function _composition_mix(c, t, x)
    return _mix(c, t, (complex(x[1], CS_STEP), complex(x[2], -CS_STEP)))
end

function _ax(c, t, x, rho)
    sx = _composition_mix(c, t, x)
    return imag(_helm(sx, rho * sx.scale)) / CS_STEP
end

function _ax_zx(c, t, x, rho)
    sx = _composition_mix(c, t, x)
    e = rho * sx.scale
    return (imag(_helm(sx, e)) / CS_STEP, imag(_zr(sx, e)) / CS_STEP)
end

@inline function _slope(s, e)
    return imag(_redp(s, complex(e, CS_STEP))) / CS_STEP
end

# ax is the directional derivative along (1,-1). The projected
# composition derivatives of A.33 are x2*ax and -x1*ax.
@inline function _logphi(a, Z, x, ax)
    g = a + (Z - 1) - log(Z)
    return (g + x[2] * ax, g - x[1] * ax)
end