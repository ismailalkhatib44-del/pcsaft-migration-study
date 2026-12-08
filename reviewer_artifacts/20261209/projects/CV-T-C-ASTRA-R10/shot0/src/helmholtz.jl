# Non-associating PC-SAFT, Gross and Sadowski (2001), Appendix A.
# This kernel deliberately accepts complex T or unconstrained complex x.
# Complex-step derivatives therefore differentiate the same Helmholtz model.

function _context(T, x, p)
    n = length(x)
    d = [
        p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        for i in 1:n
    ]
    s0 = sum(x[i] * p.m[i] for i in 1:n)
    s1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)

    f1 = (s0 - 1.0) / s0
    f2 = f1 * (s0 - 2.0) / s0
    ac = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bc = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)

    S1 = zero(T + x[1])
    S2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = 0.5 * (p.sigma[i] + p.sigma[j])
        eij_T = sqrt(p.epsilon[i] * p.epsilon[j]) *
                (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        S1 += w * eij_T
        S2 += w * eij_T^2
    end

    return (
        T=T, x=x, p=p, d=d, mbar=s0, s3=s3,
        z2ratio=s2 / s3,
        Ahs=s1 * s2 / (s0 * s3),
        Bhs=s2^3 / (s0 * s3^2),
        ac=ac, bc=bc, S1=S1, S2=S2,
        factor=(pi / 6.0) * NUMBER_DENSITY_FACTOR * s3,
    )
end

function _poly(coeff, eta)
    value = coeff[7]
    for i in 6:-1:1
        value = value * eta + coeff[i]
    end
    return value
end

# d(eta * I)/deta, evaluated without negative powers at eta = 0.
function _eta_poly_derivative(coeff, eta)
    value = 7.0 * coeff[7]
    for i in 6:-1:1
        value = value * eta + i * coeff[i]
    end
    return value
end

function _c1(c, eta)
    q = 1.0 - eta
    f = (8.0 * eta - 2.0 * eta^2) / q^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (q^2 * (2.0 - eta)^2)
    return inv(1.0 + c.mbar * f + (1.0 - c.mbar) * g)
end

function _c2(c, eta, C1)
    q = 1.0 - eta
    f = (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5
    g = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (q^3 * (2.0 - eta)^3)
    return -C1^2 * (c.mbar * f + (1.0 - c.mbar) * g)
end

function _contact_minus_one(d, z2, eta)
    q = 1.0 - eta
    return eta / q + 1.5 * d * z2 / q^2 +
           0.5 * d^2 * z2^2 / q^3
end

# Dimensionless residual molar Helmholtz energy: a = Ares/(R*T).
function _a(c, eta)
    q = 1.0 - eta
    z2 = eta * c.z2ratio

    # A.6 rearranged using density-independent moment ratios. This is
    # regular at zero density and avoids divisions by small zeta values.
    ahs = 3.0 * c.Ahs * eta / q +
          c.Bhs * eta / q^2 +
          (c.Bhs - 1.0) * log1p(-eta)
    ahc = c.mbar * ahs
    for i in eachindex(c.x)
        gm1 = _contact_minus_one(c.d[i], z2, eta)
        ahc -= c.x[i] * (c.p.m[i] - 1.0) * log1p(gm1)
    end

    number_density_A3 = 6.0 * eta / (pi * c.s3)
    I1 = _poly(c.ac, eta)
    I2 = _poly(c.bc, eta)
    adisp = -2.0 * pi * number_density_A3 * I1 * c.S1 -
            pi * number_density_A3 * c.mbar * _c1(c, eta) * I2 * c.S2
    return ahc + adisp
end

function _a_at(T, rho_mol_m3, x, p)
    c = _context(T, x, p)
    return _a(c, rho_mol_m3 * c.factor)
end

# Total compressibility factor, including the ideal contribution.
function _z(c, eta)
    q = 1.0 - eta
    z2 = eta * c.z2ratio
    zhs = eta / q +
          3.0 * c.Ahs * eta / q^2 +
          c.Bhs * (3.0 - eta) * eta^2 / q^3
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        h = 0.5 * c.d[i]
        g = 1.0 + _contact_minus_one(c.d[i], z2, eta)
        rho_dg = eta / q^2 +
                 h * (3.0 * z2 / q^2 + 6.0 * z2 * eta / q^3) +
                 h^2 * (4.0 * z2^2 / q^3 + 6.0 * z2^2 * eta / q^4)
        zhc -= c.x[i] * (c.p.m[i] - 1.0) * rho_dg / g
    end

    number_density_A3 = 6.0 * eta / (pi * c.s3)
    C1 = _c1(c, eta)
    C2 = _c2(c, eta, C1)
    I2 = _poly(c.bc, eta)
    J1 = _eta_poly_derivative(c.ac, eta)
    J2 = _eta_poly_derivative(c.bc, eta)
    zdisp = -2.0 * pi * number_density_A3 * J1 * c.S1 -
            pi * number_density_A3 * c.mbar *
            (C1 * J2 + C2 * eta * I2) * c.S2
    return 1.0 + zhc + zdisp
end

_q(c, eta) = eta * _z(c, eta)

# Slope of dimensionless pressure eta*Z with respect to eta.
function _slope(c, eta)
    h = 1.0e-20
    dz = imag(_z(c, complex(eta, h))) / h
    return _z(c, eta) + eta * dz
end

function _chemical(c, eta)
    rho = eta / c.factor
    a = _a(c, eta)
    Z = _z(c, eta)
    Z > 0.0 && isfinite(Z) ||
        throw(DomainError(Z, "fugacity requires positive finite Z"))

    n = length(c.x)
    if n == 1
        mu = [a + Z - 1.0]
    else
        gradient = zeros(n)
        h = 1.0e-20
        for k in 1:n
            xp = ComplexF64.(c.x)
            xp[k] += complex(0.0, h)
            # Hold total molar density fixed and do not normalize xp.
            gradient[k] = imag(_a_at(c.T, rho, xp, c.p)) / h
        end
        projection = sum(c.x .* gradient)
        mu = [a + Z - 1.0 + gradient[k] - projection for k in 1:n]
    end
    return (a=a, Z=Z, mu=mu, lnphi=mu .- log(Z))
end