# Gross and Sadowski (2001), Table 1. Index j=1 corresponds to power zero.
const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084,
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930,
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368,
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612,
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346,
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585,
)

# This internal function deliberately does not normalize x. Its analytic
# continuation is used for the unconstrained composition derivatives in A.33.
function _context(T, x, model::Model)
    n = length(x)
    d = [
        model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
        for i in 1:n
    ]
    c = ntuple(
        q -> (pi / 6) *
             sum(x[i] * model.m[i] * d[i]^(q - 1) for i in 1:n),
        4,
    )
    mb = sum(x[i] * model.m[i] for i in 1:n)
    f1 = (mb - 1) / mb
    f2 = (mb - 1) * (mb - 2) / mb^2
    a = ntuple(j -> A0[j] + f1 * A1[j] + f2 * A2[j], 7)
    b = ntuple(j -> B0[j] + f1 * B1[j] + f2 * B2[j], 7)

    s1 = zero(T + mb)
    s2 = zero(T + mb)
    for i in 1:n, j in 1:n
        sij = (model.sigma[i] + model.sigma[j]) / 2
        eijT = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
               (1 - model.kij[i, j]) / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        s1 += w * eijT
        s2 += w * eijT^2
    end

    return (
        T=T, x=x, model=model, d=d, c=c, mbar=mb,
        a=a, b=b, S1=s1, S2=s2,
        scale=R * T * 1e30 / (NA * c[4]),
    )
end

function _valid_context(ctx)
    return all(isfinite, ctx.c) &&
           all(v -> v > 0, ctx.c) &&
           all(isfinite, ctx.d) &&
           all(v -> v > 0, ctx.d) &&
           all(isfinite, ctx.a) && all(isfinite, ctx.b) &&
           all(isfinite, (ctx.S1, ctx.S2, ctx.scale, ctx.mbar)) &&
           ctx.scale > 0 && ctx.mbar > 0
end

# Reduced residual Helmholtz energy a=Ares/(RT), and total compressibility Z.
# All operations are analytic in T, eta, and unconstrained x. No conjugation,
# absolute values, or real-part extraction occurs in this kernel.
function _core(ctx, eta)
    c0, c1, c2, c3 = ctx.c
    mb = ctx.mbar
    u = 1 - eta
    u2 = u^2
    u3 = u^3
    u4 = u^4
    z2 = eta * c2 / c3
    rhoA = eta / c3

    q = c1 * c2 / (c0 * c3)
    bhs = c2^3 / (c0 * c3^2)

    # Algebraic reformulation of A.6: no division by eta, even at eta=0.
    ahs = 3 * q * eta / u + bhs * eta / u2 +
          (bhs - 1) * log1p(-eta)
    zhs = eta / u + 3 * q * eta / u2 +
          bhs * eta^2 * (3 - eta) / u3

    ahc = mb * ahs
    zhc = mb * zhs
    for i in eachindex(ctx.x)
        h = ctx.d[i] / 2
        gm1 = eta / u + 3 * h * z2 / u2 +
              2 * h^2 * z2^2 / u3
        g = 1 + gm1
        rhodg = eta / u2 +
                h * (3 * z2 / u2 + 6 * z2 * eta / u3) +
                h^2 * (4 * z2^2 / u3 + 6 * z2^2 * eta / u4)
        w = ctx.x[i] * (ctx.model.m[i] - 1)
        ahc -= w * log1p(gm1)
        zhc -= w * rhodg / g
    end

    i1 = ctx.a[7]
    i2 = ctx.b[7]
    q1 = 7 * ctx.a[7]
    q2 = 7 * ctx.b[7]
    for j in 6:-1:1
        i1 = i1 * eta + ctx.a[j]
        i2 = i2 * eta + ctx.b[j]
        q1 = q1 * eta + j * ctx.a[j]
        q2 = q2 * eta + j * ctx.b[j]
    end

    f = (8 * eta - 2 * eta^2) / u4
    g = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (u2 * (2 - eta)^2)
    fp = (-4 * eta^2 + 20 * eta + 8) / u^5
    gp = (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
         (u3 * (2 - eta)^3)
    C1 = 1 / (1 + mb * f + (1 - mb) * g)
    C2 = -C1^2 * (mb * fp + (1 - mb) * gp)

    adisp = -2 * pi * rhoA * i1 * ctx.S1 -
            pi * rhoA * mb * C1 * i2 * ctx.S2
    zdisp = -2 * pi * rhoA * q1 * ctx.S1 -
            pi * rhoA * mb * (C1 * q2 + C2 * eta * i2) * ctx.S2

    return (a=ahc + adisp, Z=1 + zhc + zdisp)
end

_q(ctx, eta) = eta * _core(ctx, eta).Z

function _dq(ctx, eta)
    h = 1e-20
    return imag(_q(ctx, complex(eta, h))) / h
end

_molar_density(ctx, eta) = eta / ctx.c[4] * 1e30 / NA

function _gibbs(ctx, eta)
    v = _core(ctx, eta)
    v.Z > 0 || return Inf
    return v.a + v.Z - 1 - log(v.Z)
end

function _fugacity(ctx, eta)
    v = _core(ctx, eta)
    n = length(ctx.x)
    if n == 1
        return [v.a + v.Z - 1 - log(v.Z)]
    end
    rhoA = eta / ctx.c[4]
    ax = zeros(n)
    h = 1e-20
    for k in 1:n
        xx = complex.(ctx.x)
        xx[k] += im * h
        cx = _context(ctx.T, xx, ctx.model)
        ax[k] = imag(_core(cx, rhoA * cx.c[4]).a) / h
    end
    weighted = sum(ctx.x[i] * ax[i] for i in 1:n)
    common = v.a + v.Z - 1 - log(v.Z) - weighted
    return [common + ax[i] for i in 1:n]
end

function _state_properties(ctx, eta, mw)
    v = _core(ctx, eta)
    T = ctx.T
    rhoA = eta / ctx.c[4]
    rho = rhoA * 1e30 / NA

    ht = 1e-20 * max(1.0, T)
    ct = _context(complex(T, ht), ctx.x, ctx.model)
    aT = imag(_core(ct, rhoA * ct.c[4]).a) / ht

    A = R * T * v.a
    H = -R * T^2 * aT + R * T * (v.Z - 1)
    S = -R * (v.a + T * aT)
    STP = S + R * log(v.Z)
    mass = rho * sum(ctx.x[i] * mw[i] for i in eachindex(mw)) * 1e-3

    return (
        rho_mol_m3=rho,
        rho_kg_m3=mass,
        P_Pa=rho * R * T * v.Z,
        Z=v.Z,
        Ares_J_mol=A,
        Hres_J_mol=H,
        Sres_J_mol_K=S,
        Sres_TP_J_mol_K=STP,
        lnphi=_fugacity(ctx, eta),
        eta=eta,
    )
end