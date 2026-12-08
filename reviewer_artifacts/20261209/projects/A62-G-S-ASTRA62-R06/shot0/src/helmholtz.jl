# All reduced Helmholtz energies are per molecule in units of kT,
# equivalently per mole in units of RT. Lengths in this kernel are in Å.

@inline function _coefficient(row, f1, f2)
    return row[1] + f1 * row[2] + f2 * row[3]
end

# The kernel accepts complex temperatures or compositions for exact
# first-derivative propagation by the complex-step method.
function _kernel(f::Fluid, T, x)
    x1, x2 = x
    m1, m2 = f.m
    s1, s2 = f.sigma
    e1, e2 = f.epsilon

    d1 = s1 * (1.0 - 0.12 * exp(-3.0 * e1 / T))
    d2 = s2 * (1.0 - 0.12 * exp(-3.0 * e2 / T))

    w1 = x1 * m1
    w2 = x2 * m2
    mbar = w1 + w2
    M1 = w1 * d1 + w2 * d2
    M2 = w1 * d1^2 + w2 * d2^2
    M3 = w1 * d1^3 + w2 * d2^3

    # eta = rho_mol_m3 * b
    b = PACKING_FACTOR * M3

    # Moment ratios remove the apparent zero-density singularities
    # of Appendix A.6.
    hs1 = 3.0 * M1 * M2 / M3
    hs2 = M2^3 / M3^2
    chain1 = x1 * (1.0 - m1)
    chain2 = x2 * (1.0 - m2)

    # g_ii = (1 + (r_i-1)eta)(1 + (2r_i-1)eta)/(1-eta)^3
    r1 = 0.5 * d1 * M2 / M3
    r2 = 0.5 * d2 * M2 / M3
    c1 = r1 - 1.0
    c2 = r2 - 1.0
    q1 = 2.0 * r1 - 1.0
    q2 = 2.0 * r2 - 1.0
    logcoef = hs2 - mbar - 3.0 * (chain1 + chain2)

    s12 = 0.5 * (s1 + s2)
    e12 = (1.0 - f.kij) * sqrt(e1 * e2)
    u1 = e1 / T
    u2 = e2 / T
    u12 = e12 / T

    a11 = w1^2 * s1^3
    a22 = w2^2 * s2^3
    a12 = 2.0 * w1 * w2 * s12^3
    order1 = a11 * u1 + a12 * u12 + a22 * u2
    order2 = a11 * u1^2 + a12 * u12^2 + a22 * u2^2

    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)

    # Substitution of rho_number = 6 eta / (pi M3) in A.10.
    scale1 = 12.0 * order1 / M3
    scale2 = 6.0 * mbar * order2 / M3
    a = ntuple(i -> scale1 * _coefficient(A_COEFF[i], f1, f2), 7)
    bb = ntuple(i -> scale2 * _coefficient(B_COEFF[i], f1, f2), 7)

    return (b=b, mbar=mbar, hs1=hs1, hs2=hs2, logcoef=logcoef,
            chain1=chain1, chain2=chain2,
            c1=c1, c2=c2, q1=q1, q2=q2, a=a, bb=bb)
end

@inline function _poly(c, eta)
    v = c[7]
    for i in 6:-1:1
        v = v * eta + c[i]
    end
    return v
end

# Return eta*I, its first derivative and its second derivative.
@inline function _poly2(c, eta)
    v = c[7]
    d = zero(v)
    dd = zero(v)
    for i in 6:-1:1
        dd = dd * eta + 2.0 * d
        d = d * eta + v
        v = v * eta + c[i]
    end
    return eta * v, v + eta * d, 2.0 * d + eta * dd
end

# The reciprocal is essential in the compressibility correction (A.11).
@inline function _C(mbar, eta)
    u = 1.0 - eta
    v = 2.0 - eta
    a = eta * (8.0 - 2.0 * eta) / u^4
    b = eta * (20.0 + eta * (-27.0 + eta * (12.0 - 2.0 * eta))) /
        (u * v)^2
    return 1.0 / (1.0 + mbar * a + (1.0 - mbar) * b)
end

@inline function _C2(mbar, eta)
    u = 1.0 - eta
    v = 2.0 - eta
    C = _C(mbar, eta)
    da = (8.0 + eta * (20.0 - 4.0 * eta)) / u^5
    dda = (60.0 + eta * (72.0 - 12.0 * eta)) / u^6

    # The second rational function in A.11 is also
    # 3/u^2 - 2 - 4/v^2. This form simplifies its derivatives.
    db = 6.0 / u^3 - 8.0 / v^3
    ddb = 18.0 / u^4 - 24.0 / v^4
    dden = mbar * da + (1.0 - mbar) * db
    ddden = mbar * dda + (1.0 - mbar) * ddb
    dC = -C^2 * dden
    ddC = 2.0 * C^3 * dden^2 - C^2 * ddden
    return C, dC, ddC
end

@inline function _helm(k, eta)
    u = 1.0 - eta
    hard = k.hs1 * eta / u + k.hs2 * eta / u^2 +
           k.logcoef * log1p(-eta)
    chain = k.chain1 * (log1p(k.c1 * eta) + log1p(k.q1 * eta)) +
            k.chain2 * (log1p(k.c2 * eta) + log1p(k.q2 * eta))
    disp = -eta * (_poly(k.a, eta) +
                   _C(k.mbar, eta) * _poly(k.bb, eta))
    return hard + chain + disp
end

# Analytic density derivatives of the same Helmholtz expression.
# The second output is d(eta*Z)/deta = (dP/drho)/(RT).
@inline function _curve(k, eta)
    u = 1.0 - eta
    invu = 1.0 / u
    invu2 = invu^2
    invu3 = invu2 * invu
    invu4 = invu2^2

    d = k.hs1 * invu2 + k.hs2 * (1.0 + eta) * invu3 -
        k.logcoef * invu
    dd = 2.0 * k.hs1 * invu3 + k.hs2 * (4.0 + 2.0 * eta) * invu4 -
         k.logcoef * invu2

    dc1 = k.c1 / (1.0 + k.c1 * eta)
    dq1 = k.q1 / (1.0 + k.q1 * eta)
    dc2 = k.c2 / (1.0 + k.c2 * eta)
    dq2 = k.q2 / (1.0 + k.q2 * eta)
    d += k.chain1 * (dc1 + dq1) + k.chain2 * (dc2 + dq2)
    dd -= k.chain1 * (dc1^2 + dq1^2) + k.chain2 * (dc2^2 + dq2^2)

    _, da, dda = _poly2(k.a, eta)
    b, db, ddb = _poly2(k.bb, eta)
    C, dC, ddC = _C2(k.mbar, eta)

    d -= da + dC * b + C * db
    dd -= dda + ddC * b + 2.0 * dC * db + C * ddb

    Z = 1.0 + eta * d
    slope = 1.0 + 2.0 * eta * d + eta^2 * dd
    return Z, slope
end

@inline _reduced_pressure(k, eta) = eta * first(_curve(k, eta))
@inline _slope(k, eta) = last(_curve(k, eta))

function _temperature_derivative(f, T, x, rho)
    kc = _kernel(f, complex(T, CS_STEP), x)
    return imag(_helm(kc, rho * kc.b)) / CS_STEP
end

# Constrained binary derivative da/dx1 with x2 = 1-x1, at fixed T,rho.
# The resulting projected chemical potentials are equivalent to A.33.
function _composition_derivatives(f, T, x, rho)
    if f.n == 1
        return 0.0, 0.0
    end
    xc = (complex(x[1], CS_STEP), complex(x[2], -CS_STEP))
    kc = _kernel(f, T, xc)
    ec = rho * kc.b
    ax = imag(_helm(kc, ec)) / CS_STEP
    zx = imag(first(_curve(kc, ec))) / CS_STEP
    return ax, zx
end

function _composition_derivative(f, T, x, rho)
    xc = (complex(x[1], CS_STEP), complex(x[2], -CS_STEP))
    kc = _kernel(f, T, xc)
    return imag(_helm(kc, rho * kc.b)) / CS_STEP
end