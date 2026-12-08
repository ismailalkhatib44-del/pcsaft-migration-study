# Gross and Sadowski (2001), Table 1. Order is polynomial degree 0:6.
const _A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084,
)
const _A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930,
)
const _A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368,
)
const _B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612,
)
const _B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346,
)
const _B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585,
)

function _prepare(T::Float64, x::Vector{Float64}, p::_Parameters)
    n = length(x)
    temperature = _seed(T, 1)
    # These are unconstrained composition derivatives at fixed number density.
    # Normalization is applied only to external inputs, never to these seeds.
    xd = [_seed(x[i], i + 2) for i in 1:n]
    d = [p.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / temperature)) for i in 1:n]

    mbar = _D(0.0)
    c = [_D(0.0) for _ in 1:4]
    for i in 1:n
        xm = xd[i] * p.m[i]
        mbar = mbar + xm
        for degree in 0:3
            c[degree + 1] = c[degree + 1] + xm * d[i]^degree
        end
    end
    for i in 1:4
        c[i] = (pi / 6.0) * c[i]
    end
    isfinite(mbar.v) && mbar.v > 0.0 &&
        isfinite(c[4].v) && c[4].v > 0.0 ||
        error("Invalid or non-finite segment moments.")

    # Ratios remove divisions by density in the hard-sphere energy.
    q1 = (c[2] / c[1]) * (c[3] / c[4])
    q2 = (c[3] / c[1]) * (c[3] / c[4])^2
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    ac = [_A0[j] + f1 * _A1[j] + f2 * _A2[j] for j in 1:7]
    bc = [_B0[j] + f1 * _B1[j] + f2 * _B2[j] for j in 1:7]

    s1 = _D(0.0)
    s2 = _D(0.0)
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * p.sigma[i] + 0.5 * p.sigma[j]
        epsilonij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
                    (1.0 - p.kij[i, j])
        e = epsilonij / temperature
        weight = xd[i] * xd[j] * p.m[i] * p.m[j] * sigmaij^3
        s1 = s1 + weight * e
        s2 = s2 + weight * e^2
    end
    return (
        T=T, x=x, xd=xd, m=p.m, d=d, mbar=mbar, c=c,
        q1=q1, q2=q2, ac=ac, bc=bc, s1=s1, s2=s2,
    )
end

function _horner(coefficients, eta::_D)
    value = coefficients[end]
    for j in (length(coefficients) - 1):-1:1
        value = value * eta + coefficients[j]
    end
    return value
end

function _core(ctx, rho::Float64)
    isfinite(rho) && rho >= 0.0 ||
        throw(DomainError(rho, "Internal density must be finite and nonnegative."))
    number_density = _density_seed(rho * NUMBER_DENSITY_FACTOR)
    eta = number_density * ctx.c[4]
    0.0 <= eta.v < ETA_MAX ||
        throw(DomainError(eta.v, "Packing fraction must be below closest packing."))

    h = 1.0 - eta
    zeta2 = number_density * ctx.c[3]

    # Appendix A.6 rewritten using density-independent moment ratios.
    ahs = 3.0 * ctx.q1 * eta / h +
          ctx.q2 * eta / h^2 +
          (ctx.q2 - 1.0) * log1p(-eta)

    ahc = ctx.mbar * ahs
    for i in eachindex(ctx.x)
        di2 = 0.5 * ctx.d[i]
        # g_ii - 1 avoids subtracting nearly equal values in the dilute limit.
        gminus = eta / h + di2 * 3.0 * zeta2 / h^2 +
                 di2^2 * 2.0 * zeta2^2 / h^3
        ahc = ahc - ctx.xd[i] * (ctx.m[i] - 1.0) * log1p(gminus)
    end

    I1 = _horner(ctx.ac, eta)
    I2 = _horner(ctx.bc, eta)
    denominator = 1.0 +
        ctx.mbar * (8.0 * eta - 2.0 * eta^2) / h^4 +
        (1.0 - ctx.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (h^2 * (2.0 - eta)^2)
    isfinite(denominator.v) && denominator.v != 0.0 ||
        error("Singular dispersion compressibility correction.")
    C1 = inv(denominator)

    adisp = -2.0 * pi * number_density * I1 * ctx.s1 -
            pi * number_density * ctx.mbar * C1 * I2 * ctx.s2
    a = ahc + adisp
    Z = 1.0 + a.g[2]
    P = rho * R_GAS * ctx.T * Z
    dpdrho = R_GAS * ctx.T * (Z + a.h)
    isfinite(a.v) && all(isfinite, a.g) && isfinite(a.h) &&
        isfinite(Z) && isfinite(P) && isfinite(dpdrho) ||
        error("Non-finite equation-of-state result.")
    return (a=a, Z=Z, P=P, dpdrho=dpdrho, eta=eta.v)
end

function _density_scale(ctx)
    scale = inv(NUMBER_DENSITY_FACTOR * ctx.c[4].v)
    isfinite(scale) && scale > 0.0 ||
        error("Non-finite density conversion.")
    return scale
end

_at_eta(ctx, eta::Float64) = _core(ctx, eta * _density_scale(ctx))

function _thermo(ctx, rho::Float64)
    state = _core(ctx, rho)
    state.Z > 0.0 ||
        throw(DomainError(state.Z, "Fugacity requires positive compressibility."))
    a = state.a
    RT = R_GAS * ctx.T
    logZ = log(state.Z)
    average_gradient = 0.0
    for i in eachindex(ctx.x)
        average_gradient += ctx.x[i] * a.g[i + 2]
    end
    mu = [a.v + state.Z - 1.0 + a.g[i + 2] - average_gradient
          for i in eachindex(ctx.x)]
    lnphi = [v - logZ for v in mu]

    A = RT * a.v
    H = RT * (-ctx.T * a.g[1] + state.Z - 1.0)
    S_density = R_GAS * (-ctx.T * a.g[1] - a.v)
    S_pressure = S_density + R_GAS * logZ
    G = RT * (a.v + state.Z - 1.0 - logZ)
    all(isfinite, (A, H, S_density, S_pressure, G)) &&
        all(isfinite, lnphi) && all(isfinite, mu) ||
        error("Non-finite thermodynamic property.")
    return (
        rho_mol_m3=rho,
        P_Pa=state.P,
        Z=state.Z,
        Ares_J_mol=A,
        Hres_J_mol=H,
        Sres_J_mol_K=S_density,
        Sres_PT_J_mol_K=S_pressure,
        Gres_J_mol=G,
        lnphi=lnphi,
        mures_over_RT=mu,
        eta=state.eta,
        dp_drho_Pa_m3_mol=state.dpdrho,
        converged=true,
        message="",
    )
end

function _properties(ctx, rho::Float64, masses::Vector{Float64})
    properties = _thermo(ctx, rho)
    mean_mass = 0.0
    for i in eachindex(ctx.x)
        mean_mass += ctx.x[i] * masses[i]
    end
    mass_density = rho * mean_mass / 1000.0
    isfinite(mass_density) || error("Non-finite mass density.")
    return merge(properties, (rho_kg_m3=mass_density,))
end