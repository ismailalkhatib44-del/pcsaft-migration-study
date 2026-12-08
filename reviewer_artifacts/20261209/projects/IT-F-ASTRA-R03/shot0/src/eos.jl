# Gross and Sadowski (2001), Table 1. Each tuple contains the three
# chain-length coefficients for one density power, starting with power zero.
const A_COEFFICIENTS = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)

const B_COEFFICIENTS = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

# This kernel intentionally also accepts complex T or independently perturbed
# mole fractions. Normalization belongs at the public boundary, not here:
# Appendix A composition partial derivatives hold other mole fractions fixed.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    seed = zero(T + x[1])
    M0 = seed
    M1 = seed
    M2 = seed
    M3 = seed
    for i in 1:n
        xm = x[i] * p.m[i]
        M0 += xm
        M1 += xm * d[i]
        M2 += xm * d[i]^2
        M3 += xm * d[i]^3
    end

    f1 = (M0 - 1) / M0
    f2 = f1 * (M0 - 2) / M0
    aa = ntuple(i -> A_COEFFICIENTS[i][1] +
                      f1 * A_COEFFICIENTS[i][2] +
                      f2 * A_COEFFICIENTS[i][3], 7)
    bb = ntuple(i -> B_COEFFICIENTS[i][1] +
                      f1 * B_COEFFICIENTS[i][2] +
                      f2 * B_COEFFICIENTS[i][3], 7)

    S1 = seed
    S2 = seed
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2
        eij_over_T = sqrt(p.epsilon[i] * p.epsilon[j]) *
                     (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        S1 += weight * eij_over_T
        S2 += weight * eij_over_T^2
    end

    return (
        T=T, x=x, m=p.m, d=d,
        M0=M0, M1=M1, M2=M2, M3=M3,
        aa=aa, bb=bb, S1=S1, S2=S2,
        factor=(pi / 6) * MOL_TO_A3 * M3,
    )
end

# Returns reduced residual Helmholtz energy a=Ares/(RT) and full Z.
# Algebraic moment ratios remove all division by density from the hard-sphere
# expression. log1p preserves the dilute-gas limit, including eta == 0.
function _at_eta(eta, c)
    v = 1 - eta
    z2 = eta * c.M2 / c.M3
    r1 = c.M1 * c.M2 / (c.M0 * c.M3)
    r2 = c.M2^3 / (c.M0 * c.M3^2)

    ahs = 3 * eta * r1 / v + eta * r2 / v^2 +
          (r2 - 1) * log1p(-eta)
    zhs = eta / v + 3 * eta * r1 / v^2 +
          eta^2 * r2 * (3 - eta) / v^3

    ahc = c.M0 * ahs
    zhc = c.M0 * zhs
    for i in eachindex(c.x)
        q = c.d[i] / 2
        gm1 = eta / v + q * 3 * z2 / v^2 +
              q^2 * 2 * z2^2 / v^3
        rdg = eta / v^2 +
              q * (3 * z2 / v^2 + 6 * z2 * eta / v^3) +
              q^2 * (4 * z2^2 / v^3 + 6 * z2^2 * eta / v^4)
        weight = c.x[i] * (c.m[i] - 1)
        ahc -= weight * log1p(gm1)
        zhc -= weight * rdg / (1 + gm1)
    end

    D1 = (8 * eta - 2 * eta^2) / v^4
    D2 = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
         (v^2 * (2 - eta)^2)
    C1 = 1 / (1 + c.M0 * D1 + (1 - c.M0) * D2)
    C2 = -C1^2 * (
        c.M0 * (-4 * eta^2 + 20 * eta + 8) / v^5 +
        (1 - c.M0) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (v^3 * (2 - eta)^3)
    )

    # Horner evaluation of I and d(eta*I)/deta.
    I1 = zero(eta + c.aa[1])
    I2 = zero(eta + c.bb[1])
    J1 = zero(I1)
    J2 = zero(I2)
    for i in 7:-1:1
        I1 = I1 * eta + c.aa[i]
        I2 = I2 * eta + c.bb[i]
        J1 = J1 * eta + i * c.aa[i]
        J2 = J2 * eta + i * c.bb[i]
    end

    number_density = 6 * eta / (pi * c.M3)
    adisp = -2 * pi * number_density * I1 * c.S1 -
             pi * number_density * c.M0 * C1 * I2 * c.S2
    zdisp = -2 * pi * number_density * J1 * c.S1 -
             pi * number_density * c.M0 *
             (C1 * J2 + C2 * eta * I2) * c.S2

    return (a=ahc + adisp, Z=1 + zhc + zdisp,
            a_hc=ahc, a_disp=adisp, Z_hc=zhc, Z_disp=zdisp)
end

_pressure_eta(eta, ctx) = (R * ctx.T / ctx.factor) * eta * _at_eta(eta, ctx).Z

# Dimensionless slope: dP/drho_molar divided by RT.
function _slope(eta, ctx)
    s = _at_eta(complex(eta, COMPLEX_STEP), ctx)
    return real(s.Z) + eta * imag(s.Z) / COMPLEX_STEP
end

# Derivatives of the analytic Helmholtz kernel include the direct chain
# derivative -(m_k-1)*log(g_kk), omitted in printed Eq. A.35.
function _chemical(ctx, eta, p::Parameters)
    s = _at_eta(eta, ctx)
    rho = eta / ctx.factor
    n = length(ctx.x)
    grad = zeros(n)
    for k in 1:n
        xx = ComplexF64.(ctx.x)
        xx[k] += im * COMPLEX_STEP
        cc = _prepare(ctx.T, xx, p)
        grad[k] = imag(_at_eta(rho * cc.factor, cc).a) / COMPLEX_STEP
    end
    weighted = sum(ctx.x .* grad)
    mu = grad .+ (s.a + s.Z - 1 - weighted)
    return (eos=s, mu=mu)
end