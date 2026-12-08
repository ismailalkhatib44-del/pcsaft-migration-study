# Gross and Sadowski (2001), Table 1. Each tuple contains the
# coefficients in ascending order of the packing-fraction power.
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

# Construct all coefficients that are independent of density.
# q is a normalized two-entry tuple, including for the pure-fluid limit.
# The arithmetic also accepts complex T or composition perturbations.
function _curve(p::Parameters, q, T=p.T)
    x1, x2 = q
    m1, m2 = p.m
    s1, s2 = p.sigma
    e1, e2 = p.epsilon
    d1 = s1 * (1.0 - 0.12 * exp(-3.0 * e1 / T))
    d2 = s2 * (1.0 - 0.12 * exp(-3.0 * e2 / T))
    w1 = x1 * m1
    w2 = x2 * m2
    mbar = w1 + w2
    M1 = w1 * d1 + w2 * d2
    M2 = w1 * d1^2 + w2 * d2^2
    M3 = w1 * d1^3 + w2 * d2^3

    # eta = b * rho_mol_m3
    b = (pi / 6.0) * ANGSTROM_DENSITY * M3

    # Factoring powers of eta out of the hard-sphere moments
    # eliminates divisions by vanishing density in Appendix A.6.
    h1 = 3.0 * M1 * M2 / M3
    h2 = M2^3 / M3^2
    t1 = 0.5 * d1 * M2 / M3
    t2 = 0.5 * d2 * M2 / M3
    bond1 = x1 * (m1 - 1.0)
    bond2 = x2 * (m2 - 1.0)

    # A.12-A.15. The two cross terms are identical.
    s12 = 0.5 * (s1 + s2)
    u1 = e1 / T
    u2 = e2 / T
    u12 = sqrt(e1 * e2) * (1.0 - p.k12) / T
    l11 = w1^2 * s1^3
    l22 = w2^2 * s2^3
    l12 = 2.0 * w1 * w2 * s12^3
    E1 = l11 * u1 + l22 * u2 + l12 * u12
    E2 = l11 * u1^2 + l22 * u2^2 + l12 * u12^2
    f1 = 12.0 * E1 / M3
    f2 = 6.0 * mbar * E2 / M3

    r1 = (mbar - 1.0) / mbar
    r2 = r1 * (mbar - 2.0) / mbar
    ac = ntuple(i -> A0[i] + r1 * A1[i] + r2 * A2[i], 7)
    bc = ntuple(i -> B0[i] + r1 * B1[i] + r2 * B2[i], 7)

    return (b=b, mbar=mbar, h1=h1, h2=h2, t1=t1, t2=t2,
            bond1=bond1, bond2=bond2, f1=f1, f2=f2, ac=ac, bc=bc)
end

# Simultaneous Horner evaluation of I and d(eta*I)/deta.
@inline function _integral(coeff, eta)
    val = coeff[7]
    deriv = zero(eta + val)
    for i in 6:-1:1
        deriv = deriv * eta + val
        val = val * eta + coeff[i]
    end
    return val, val + eta * deriv
end

# C1 and its packing-fraction derivative, A.11 and A.31.
@inline function _compressibility_term(eta, mbar)
    u = 1.0 - eta
    v = 2.0 - eta
    uv = u * v
    a = eta * (8.0 - 2.0 * eta) / u^4
    b = eta * (20.0 + eta * (-27.0 + eta * (12.0 - 2.0 * eta))) / uv^2
    C = inv(1.0 + mbar * a + (1.0 - mbar) * b)
    da = (8.0 + eta * (20.0 - 4.0 * eta)) / u^5
    db = (40.0 + eta * (-48.0 + eta * (12.0 + 2.0 * eta))) / uv^3
    dC = -C^2 * (mbar * da + (1.0 - mbar) * db)
    return C, dC
end

@inline function _bond_z(t, u)
    return (t / (1.0 + t) + 2.0 * t / (1.0 + 2.0 * t)) / u
end

@inline function _bond_a(t)
    return log1p(t) + log1p(2.0 * t)
end

# Reduced molar residual Helmholtz energy and Z-1.
# The contact value g_ii factors as (1+t)(1+2t)/(1-eta).
# The log(1-eta) terms combine because sum(x_i) = 1.
@inline function _eos(c, eta, energy::Bool=true)
    u = 1.0 - eta
    r = eta / u
    t1 = c.t1 * r
    t2 = c.t2 * r

    zhc = c.h1 * eta / u^2 +
          c.h2 * eta * (1.0 + eta) / u^3 -
          (c.h2 - 1.0) * r -
          c.bond1 * _bond_z(t1, u) -
          c.bond2 * _bond_z(t2, u)

    I1, J1 = _integral(c.ac, eta)
    I2, J2 = _integral(c.bc, eta)
    C, dC = _compressibility_term(eta, c.mbar)
    zdisp = -eta * (c.f1 * J1 + c.f2 * (C * J2 + eta * dC * I2))
    zr = zhc + zdisp

    if !energy
        return zero(zr), zr
    end

    ahc = c.h1 * r + c.h2 * eta / u^2 +
          (c.h2 - 1.0) * log1p(-eta) -
          c.bond1 * _bond_a(t1) -
          c.bond2 * _bond_a(t2)
    adisp = -eta * (c.f1 * I1 + c.f2 * C * I2)
    return ahc + adisp, zr
end

@inline _Z(c, eta) = 1.0 + last(_eos(c, eta, false))

# D = (dP/drho)/(RT) at constant temperature and composition.
@inline function _stiffness(c, eta)
    e = complex(eta, CS_STEP)
    return imag(e * _Z(c, e)) / CS_STEP
end

# Binary derivatives along the composition simplex at fixed T and rho.
# Differentiating the full energy includes both the explicit x_i factors
# in the chain term and the implicit dependence of the packing fraction.
function _composition_derivatives(p, q, rho)
    qc = (complex(q[1], CS_STEP), complex(q[2], -CS_STEP))
    c = _curve(p, qc)
    a, zr = _eos(c, rho * c.b)
    return imag(a) / CS_STEP, imag(zr) / CS_STEP
end

# This additional curvature is needed only for equilibrium iterations.
# A centered difference acts on the complex-step first derivative.
function _composition_curvature(p, q, rho)
    m1, m2 = p.m
    s1, s2 = p.sigma
    volume1 = m1 * s1^3
    volume2 = m2 * s2^3
    vbar = q[1] * volume1 + q[2] * volume2
    mbar = q[1] * m1 + q[2] * m2
    h = 1.0e-5 * min(1.0, vbar / max(volume1, volume2),
                     mbar / max(m1, m2))
    qp = (q[1] + h, q[2] - h)
    qm = (q[1] - h, q[2] + h)
    ap = first(_composition_derivatives(p, qp, rho))
    am = first(_composition_derivatives(p, qm, rho))
    return (ap - am) / (2.0 * h)
end