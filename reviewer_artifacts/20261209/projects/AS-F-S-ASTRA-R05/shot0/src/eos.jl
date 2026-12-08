# Gross and Sadowski (2001), Table 1.
# Each tuple is a column, ordered by polynomial degree 0 through 6.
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

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    sigmaij3::Matrix{Float64}
    epsilonij::Matrix{Float64}
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a one-dimensional vector"))
    return [Float64(a) for a in v]
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    (isfinite(v) && v > 0.0) ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return v
end

function _composition(x, n)
    xx = _vector(x, "x")
    length(xx) == n || throw(ArgumentError("composition length must equal $n"))
    all(a -> isfinite(a) && a >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    s = sum(xx)
    (isfinite(s) && s > 0.0 && abs(s - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    return xx ./ s
end

function _parameters(m, sigma_A, epsilon_K, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("only one or two components are supported"))
    (length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("parameter vector lengths must agree"))
    for (name, values) in (("m", mm), ("sigma_A", ss), ("epsilon_K", ee))
        all(a -> isfinite(a) && a > 0.0, values) ||
            throw(ArgumentError("$name entries must be finite and positive"))
    end
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an $n by $n matrix"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in 1:n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    kk = 0.5 .* (kk .+ transpose(kk))
    for i in 1:n
        kk[i, i] = 0.0
    end
    sigmaij3 = zeros(n, n)
    epsilonij = zeros(n, n)
    for i in 1:n, j in 1:n
        sigmaij3[i, j] = ((ss[i] + ss[j]) / 2.0)^3
        epsilonij[i, j] = sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - kk[i, j])
    end
    return Parameters(mm, ss, ee, kk, sigmaij3, epsilonij)
end

function _masses(molar_mass_g_mol, n)
    masses = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar mass vector length must equal $n"))
    all(a -> isfinite(a) && a > 0.0, masses) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return masses
end

# No normalization is done inside this function: derivatives with respect to
# composition must treat all x_i as independent, as in Appendix A.33.
function _context(T, x, p::Parameters)
    n = length(p.m)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    c0 = zero(d[1] + x[1])
    c1 = zero(c0)
    c2 = zero(c0)
    c3 = zero(c0)
    for i in 1:n
        w = x[i] * p.m[i]
        c0 = c0 + w
        c1 = c1 + w * d[i]
        c2 = c2 + w * d[i]^2
        c3 = c3 + w * d[i]^3
    end
    u = (c0 - 1.0) / c0
    v = u * (c0 - 2.0) / c0
    aa = ntuple(i -> A0[i] + u * A1[i] + v * A2[i], 7)
    bb = ntuple(i -> B0[i] + u * B1[i] + v * B2[i], 7)
    s1 = zero(c0 + T)
    s2 = zero(s1)
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * p.m[i] * p.m[j] * p.sigmaij3[i, j]
        e = p.epsilonij[i, j] / T
        s1 = s1 + w * e
        s2 = s2 + w * e^2
    end
    weights = [x[i] * (p.m[i] - 1.0) for i in 1:n]
    return (
        d=d, mbar=c0, c1=c1, c2=c2, c3=c3,
        ratio=c2^3 / (c0 * c3^2),
        pack=(pi / 6.0) * NUMBER_DENSITY_FACTOR * c3,
        a=aa, b=bb, s1=s1, s2=s2, weights=weights,
    )
end

function _check_context(ctx)
    (isfinite(ctx.pack) && ctx.pack > 0.0) ||
        throw(ArgumentError("parameters produce an unrepresentable density scale"))
    return ctx
end

# Dimensionless residual molar Helmholtz energy Ares/(R*T).
# Rewriting A.6 using density-independent moment ratios avoids 0/0 at rho=0.
function _ares(rho, ctx)
    eta = rho * ctx.pack
    q = 1.0 - eta
    zeta2 = eta * ctx.c2 / ctx.c3

    ahs = 3.0 * ctx.c1 * ctx.c2 / (ctx.mbar * ctx.c3) * eta / q +
          ctx.ratio * eta / q^2 +
          (ctx.ratio - 1.0) * log1p(-eta)

    ahc = ctx.mbar * ahs
    for i in eachindex(ctx.d)
        di = ctx.d[i]
        # A.7, with its squared denominator in the second term.
        gminusone = eta / q +
                    1.5 * di * zeta2 / q^2 +
                    0.5 * di^2 * zeta2^2 / q^3
        ahc = ahc - ctx.weights[i] * log1p(gminusone)
    end

    i1 = ctx.a[7]
    i2 = ctx.b[7]
    for i in 6:-1:1
        i1 = i1 * eta + ctx.a[i]
        i2 = i2 * eta + ctx.b[i]
    end

    c1inv = 1.0 +
            ctx.mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
            (1.0 - ctx.mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (q * (2.0 - eta))^2

    rhon = NUMBER_DENSITY_FACTOR * rho
    adisp = -pi * rhon *
            (2.0 * i1 * ctx.s1 + ctx.mbar * i2 * ctx.s2 / c1inv)
    return ahc + adisp
end

function _eos(rho::Float64, T::Float64, ctx)
    a = _ares(Jet(rho, 1.0, 0.0), ctx)
    z = 1.0 + rho * a.d
    pressure = rho * R * T * z
    dp = R * T * (1.0 + 2.0 * rho * a.d + rho^2 * a.dd)
    return (a=a.v, z=z, p=pressure, dp=dp, arho=a.d, arr=a.dd)
end

function _at_eta(eta::Float64, T::Float64, ctx)
    rho = eta / ctx.pack
    return merge(_eos(rho, T, ctx), (rho=rho, eta=eta))
end

function _composition_derivatives(rho, T, x, p)
    n = length(x)
    ax = zeros(n)
    for i in 1:n
        xd = [Jet(x[j], j == i ? 1.0 : 0.0, 0.0) for j in 1:n]
        ax[i] = _ares(rho, _context(T, xd, p)).d
    end
    return ax
end

function _chemical(rho::Float64, T::Float64, x, p, ctx)
    e = _eos(rho, T, ctx)
    ax = _composition_derivatives(rho, T, x, p)
    projection = sum(x .* ax)
    mu = [e.a + e.z - 1.0 + ax[i] - projection for i in eachindex(x)]
    return e, mu
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous EOS point at specified molar density. Density may be zero.
The result contains P_Pa, Z, Ares_J_mol, and converged. Negative calculated
pressure is retained; it is a possible EOS result and is not a positive-pressure
equilibrium state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("density must be finite and nonnegative"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    ctx = _check_context(_context(T, xx, p))
    rho * ctx.pack < ETA_MAX ||
        throw(DomainError(rho, "density exceeds the segment packing limit"))
    e = _eos(rho, T, ctx)
    ok = all(isfinite, (e.p, e.z, e.a, e.dp))
    return (
        P_Pa=e.p,
        Z=e.z,
        Ares_J_mol=R * T * e.a,
        converged=ok,
        packing_fraction=rho * ctx.pack,
        dP_drho_J_mol=e.dp,
        mechanically_stable=isfinite(e.dp) && e.dp > 0.0,
        message=ok ? "EOS evaluated" : "nonfinite EOS evaluation",
    )
end