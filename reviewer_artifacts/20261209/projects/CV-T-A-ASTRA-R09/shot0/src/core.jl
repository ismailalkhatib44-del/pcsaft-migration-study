# Gross and Sadowski (2001), Table 1. Rows correspond to powers eta^0 ... eta^6.
const A_COEFF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)

const B_COEFF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

function _diameters(T, model)
    return [model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
            for i in eachindex(model.m)]
end

# rho_mol_m3 = eta * rho_scale.
function _rho_scale(T, x, model)
    d = _diameters(T, model)
    s3 = sum(x[i] * model.m[i] * d[i]^3 for i in eachindex(x))
    scale = 1 / ((pi / 6) * N_A * ANGSTROM3 * s3)
    (isfinite(scale) && scale > 0) ||
        error("Parameters produce an invalid density scale")
    return scale
end

# This kernel is analytic in T, rho and the independent x_i. In particular,
# it must not normalize x: unconstrained composition derivatives are needed
# in the residual chemical potential (Appendix A.33).
function _eos(T, rho, x, model)
    n = length(model.m)
    d = _diameters(T, model)
    s0 = sum(x[i] * model.m[i] for i in 1:n)
    s1 = sum(x[i] * model.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * model.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * model.m[i] * d[i]^3 for i in 1:n)

    number_density = rho * N_A * ANGSTROM3
    zeta2 = (pi / 6) * number_density * s2
    eta = (pi / 6) * number_density * s3
    t = 1 - eta

    # Algebraically equivalent to A.6, with density factors cancelled.
    # This form has a well-defined, cancellation-resistant rho -> 0 limit.
    u = s1 * s2 / (s0 * s3)
    v = s2^3 / (s0 * s3^2)
    ahs = 3 * u * eta / t + v * eta / t^2 + (v - 1) * log1p(-eta)
    zhs = eta / t + 3 * u * eta / t^2 +
          v * eta^2 * (3 - eta) / t^3

    ahc = s0 * ahs
    zhc = s0 * zhs
    for i in 1:n
        halfd = d[i] / 2
        # A.7: the middle denominator is squared.
        gm1 = eta / t + 3 * halfd * zeta2 / t^2 +
              2 * halfd^2 * zeta2^2 / t^3
        g = 1 + gm1
        rhodg = eta / t^2 +
                halfd * (3 * zeta2 / t^2 + 6 * zeta2 * eta / t^3) +
                halfd^2 * (4 * zeta2^2 / t^3 +
                           6 * zeta2^2 * eta / t^4)
        chain = x[i] * (model.m[i] - 1)
        ahc -= chain * log1p(gm1)
        zhc -= chain * rhodg / g
    end

    # A.11, including the reciprocal omitted in one printed expansion.
    c1 = 1 / (1 + s0 * (8 * eta - 2 * eta^2) / t^4 +
              (1 - s0) * (20 * eta - 27 * eta^2 +
               12 * eta^3 - 2 * eta^4) / (t^2 * (2 - eta)^2))
    c2 = -c1^2 * (
        s0 * (-4 * eta^2 + 20 * eta + 8) / t^5 +
        (1 - s0) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (t^3 * (2 - eta)^3))

    f1 = (s0 - 1) / s0
    f2 = f1 * (s0 - 2) / s0
    i1 = zero(eta + s0)
    i2 = zero(eta + s0)
    j1 = zero(eta + s0)
    j2 = zero(eta + s0)
    # Horner evaluation of I and d(eta*I)/deta.
    for k in 7:-1:1
        aa = A_COEFF[k][1] + f1 * A_COEFF[k][2] + f2 * A_COEFF[k][3]
        bb = B_COEFF[k][1] + f1 * B_COEFF[k][2] + f2 * B_COEFF[k][3]
        i1 = i1 * eta + aa
        i2 = i2 * eta + bb
        j1 = j1 * eta + k * aa
        j2 = j2 * eta + k * bb
    end

    mix1 = zero(T + rho + s0)
    mix2 = zero(T + rho + s0)
    for i in 1:n, j in 1:n
        sigmaij = (model.sigma[i] + model.sigma[j]) / 2
        eij = sqrt(model.epsilon[i] * model.epsilon[j]) *
              (1 - model.kij[i, j]) / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        mix1 += w * eij
        mix2 += w * eij^2
    end

    adisp = -2 * pi * number_density * i1 * mix1 -
             pi * number_density * s0 * c1 * i2 * mix2
    zdisp = -2 * pi * number_density * j1 * mix1 -
             pi * number_density * s0 * (c1 * j2 + c2 * eta * i2) * mix2
    a = ahc + adisp
    Z = 1 + zhc + zdisp
    return (a=a, Z=Z, P=rho * R * T * Z, eta=eta)
end

function _finite_eos(q)
    all(isfinite, (q.a, q.Z, q.P, q.eta)) ||
        error("PC-SAFT evaluation produced a nonfinite result")
    return nothing
end

function _chemical(T, rho, x, model)
    q = _eos(T, rho, x, model)
    n = length(x)
    if n == 1
        return q, [q.a + q.Z - 1]
    end
    gradient = zeros(n)
    xc = ComplexF64.(x)
    for i in 1:n
        xc[i] = complex(x[i], COMPLEX_STEP)
        gradient[i] = imag(_eos(T, rho, xc, model).a) / COMPLEX_STEP
        xc[i] = complex(x[i], 0.0)
    end
    correction = sum(x .* gradient)
    mu = [q.a + q.Z - 1 + gradient[i] - correction for i in 1:n]
    return q, mu
end

function _dpdrho(T, rho, x, model)
    h = COMPLEX_STEP * max(rho, 1.0)
    return imag(_eos(T, complex(rho, h), x, model).P) / h
end

# Dimensionless isothermal pressure slope dP/drho / (R*T).
function _slope_eta(T, eta, x, model, scale)
    rc = scale * complex(eta, COMPLEX_STEP)
    return imag(_eos(T, rc, x, model).P) /
           (COMPLEX_STEP * scale * R * T)
end