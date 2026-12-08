# Gross and Sadowski (2001), Table 1.
# Rows correspond to polynomial orders 0 through 6.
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

# All entries are constant along a fixed-T, fixed-composition isotherm.
# The scalar type also permits derivatives of the isotherm parameters.

struct Curve{S}
    pack::S
    mbar::S
    hs1::S
    hs2::S
    contact1::S
    contact2::S
    bond1::S
    bond2::S
    disp1::S
    disp2::S
    a::NTuple{7,S}
    b::NTuple{7,S}
end

@inline _cube(z) = z * z * z

function _curve(T, x1, x2, mix::Mixture)
    s1 = mix.first
    s2 = mix.second

    # Effective hard-sphere segment diameters, Eq. A.9, in angstrom.
    e1 = s1.epsilon / T
    e2 = s2.epsilon / T
    d1 = s1.sigma * (1.0 - 0.12 * exp(-3.0 * e1))
    d2 = s2.sigma * (1.0 - 0.12 * exp(-3.0 * e2))

    w1 = x1 * s1.m
    w2 = x2 * s2.m
    mbar = w1 + w2

    # M_n = sum(x_i m_i d_i^n), zeta_n = pi rho_number M_n / 6.
    M1 = w1 * d1 + w2 * d2
    M2 = w1 * d1 * d1 + w2 * d2 * d2
    M3 = w1 * _cube(d1) + w2 * _cube(d2)

    pack = PACKING_FACTOR * M3
    hs1 = 3.0 * M1 * M2 / M3
    hs2 = _cube(M2) / (M3 * M3)
    contact1 = 0.5 * d1 * M2 / M3
    contact2 = 0.5 * d2 * M2 / M3
    bond1 = x1 * (s1.m - 1.0)
    bond2 = x2 * (s2.m - 1.0)

    # Lorentz-Berthelot combining rules, A.12-A.15.
    sigma12 = 0.5 * (s1.sigma + s2.sigma)
    e12 = (sqrt(s1.epsilon) * sqrt(s2.epsilon) *
           (1.0 - mix.kij)) / T

    pair11 = w1 * w1 * _cube(s1.sigma)
    pair12 = 2.0 * w1 * w2 * _cube(sigma12)
    pair22 = w2 * w2 * _cube(s2.sigma)

    first_sum = pair11 * e1 + pair12 * e12 + pair22 * e2
    second_sum = pair11 * e1 * e1 + pair12 * e12 * e12 +
                 pair22 * e2 * e2

    # Substitute rho_number = 6 eta / (pi M3) in A.10.
    disp1 = 12.0 * first_sum / M3
    disp2 = 6.0 * mbar * second_sum / M3

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar

    a = ntuple(i -> UNIVERSAL[i][1] + f1 * UNIVERSAL[i][2] +
                    f2 * UNIVERSAL[i][3], 7)
    b = ntuple(i -> UNIVERSAL[i][4] + f1 * UNIVERSAL[i][5] +
                    f2 * UNIVERSAL[i][6], 7)

    return Curve(pack, mbar, hs1, hs2, contact1, contact2,
                 bond1, bond2, disp1, disp2, a, b)
end

function _isotherm(T, x, mix)
    curve = _curve(T, x[1], x[2], mix)
    isfinite(curve.pack) && curve.pack > 0.0 ||
        throw(DomainError(curve.pack, "Invalid packing fraction scale"))
    return curve
end

function _composition_curve(T, x, mix)
    return _curve(T, Jet(x[1], 0.0, 1.0),
                  Jet(x[2], 0.0, -1.0), mix)
end

function _temperature_curve(T, x, mix)
    return _curve(Jet(T, 0.0, T),
                  Jet(x[1], 0.0, 0.0),
                  Jet(x[2], 0.0, 0.0), mix)
end

@inline function _polynomial(coeff, eta)
    p = coeff[7]
    for i in 6:-1:1
        p = coeff[i] + eta * p
    end
    return p
end

@inline function _log_contact(h, t, log_free)
    # A.7 at i=j, factored into two positive linear factors.
    q = h * t
    return log1p(q) + log1p(2.0 * q) - log_free
end

function _alpha(curve::Curve, eta)
    # Reduced residual Helmholtz free energy, Ares/(nRT).
    # The moment ratios remove divisions by eta from the hard-sphere
    # expression, preserving the analytic zero-density limit.
    invfree = inv(1.0 - eta)
    t = eta * invfree
    log_free = log1p(-eta)

    hard_sphere = curve.hs1 * t +
                  curve.hs2 * t * invfree +
                  (curve.hs2 - curve.mbar) * log_free

    hard_chain = hard_sphere -
                 curve.bond1 * _log_contact(curve.contact1, t, log_free) -
                 curve.bond2 * _log_contact(curve.contact2, t, log_free)

    # One-fluid compressibility correction, A.11.
    u2 = invfree * invfree
    q = invfree / (2.0 - eta)

    repulsive = eta * (8.0 - 2.0 * eta) * u2 * u2
    chain = eta * (20.0 + eta * (-27.0 + eta * (12.0 - 2.0 * eta))) *
            q * q
    C1 = inv(1.0 + curve.mbar * repulsive +
             (1.0 - curve.mbar) * chain)

    I1 = _polynomial(curve.a, eta)
    I2 = _polynomial(curve.b, eta)

    dispersion = -eta * (curve.disp1 * I1 + curve.disp2 * C1 * I2)
    return hard_chain + dispersion
end

@inline function _at_density(curve::Curve, rho::Float64)
    return _alpha(curve, curve.pack * Jet(rho, rho, 0.0))
end

@inline function _at_packing(curve::Curve{Float64}, eta::Float64)
    return _alpha(curve, Jet(eta, eta, 0.0))
end

@inline _slope(a::Jet) = 1.0 + 2.0 * a.r + a.rr

@inline function _scaled_pressure_slope(curve::Curve{Float64}, eta::Float64)
    a = _at_packing(curve, eta)
    # p_scaled = P * pack / (RT) = eta * Z.
    # Its derivative with respect to eta is (dP/drho)/(RT).
    return eta * (1.0 + a.r), _slope(a)
end