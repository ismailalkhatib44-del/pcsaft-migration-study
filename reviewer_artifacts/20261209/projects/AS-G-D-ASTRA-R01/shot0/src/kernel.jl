const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const PI = Float64(pi)
const PI6 = PI / 6.0

# Converts mol/m^3 to molecules/angstrom^3.
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_LIMIT = PI / (3.0 * sqrt(2.0))
const ETA_MAX = ETA_LIMIT * (1.0 - 1.0e-10)

# Rows are polynomial orders 0:6; columns are a0, a1, a2.
# Precision is retained from the supplied PERTPAR routine.
const A_COEFF = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

# The integer multipliers in the source are applied exactly once here.
const B_COEFF = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (1.11913959304690 * 2, 0.34975477607218 * 2, -0.12787874908050 * 2),
    (-1.33419498282114 * 3, 1.29752244631769 * 3, -3.05195205099107 * 3),
    (-5.25089420371162 * 4, -4.30386791194303 * 4, 5.16051899359931 * 4),
    (5.37112827253230 * 5, 38.5344528930499 * 5, -7.76088601041257 * 5),
    (34.4252230677698 * 6, -26.9710769414608 * 6, 15.6044623461691 * 6),
    (-50.8003365888685 * 7, -23.6010990650801 * 7, -4.23812936930675 * 7)
)

function _positive_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    z = Float64(v)
    isfinite(z) && z > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    z
end

function _real_vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) ||
        throw(ArgumentError("$name must contain finite numbers"))
    w
end

function _parameters(T, x, m, sigma, epsilon, kij; masses=nothing)
    temperature = _positive_scalar(T, "temperature")
    xx = _real_vector(x, "composition")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("only one or two components are supported"))
    all(z -> z >= 0, xx) ||
        throw(ArgumentError("mole fractions cannot be negative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0 ||
        throw(ArgumentError("composition must have a positive finite sum"))
    xx ./= sx

    mm = _real_vector(m, "m")
    ss = _real_vector(sigma, "sigma_A")
    ee = _real_vector(epsilon, "epsilon_K")
    for (v, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(v) == n ||
            throw(ArgumentError("$name must have $n entries"))
        all(z -> z > 0, v) ||
            throw(ArgumentError("$name entries must be positive"))
    end

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(z -> z isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(kk[i, i]) <= 64 * eps(Float64) ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            tol = 64 * eps(Float64) * max(1.0, abs(kk[i, j]), abs(kk[j, i]))
            abs(kk[i, j] - kk[j, i]) <= tol ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = v
            kk[j, i] = v
        end
    end

    mass = masses === nothing ? ones(n) :
           _real_vector(masses, "molar_mass_g_mol")
    length(mass) == n ||
        throw(ArgumentError("molar_mass_g_mol must have $n entries"))
    all(z -> z > 0, mass) ||
        throw(ArgumentError("molar masses must be positive"))

    (T=temperature, x=xx, m=mm, sigma=ss, epsilon=ee, kij=kk, mass=mass)
end

# Internal compositions must not be renormalized: composition derivatives
# are unconstrained partial derivatives at fixed T and molecular density.
function _context(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]

    c0 = zero(T + x[1])
    c1 = zero(c0)
    c2 = zero(c0)
    c3 = zero(c0)
    for i in 1:n
        w = x[i] * m[i]
        c0 += w
        c1 += w * d[i]
        c2 += w * d[i]^2
        c3 += w * d[i]^3
    end
    mbar = c0
    c = (PI6 * c0, PI6 * c1, PI6 * c2, PI6 * c3)

    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    aa = [r[1] + f1 * r[2] + f2 * r[3] for r in A_COEFF]
    bb = [r[1] + f1 * r[2] + f2 * r[3] for r in B_COEFF]

    s1 = zero(c0)
    s2 = zero(c0)
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = (1.0 - kij[i, j]) * sqrt(epsilon[i]) * sqrt(epsilon[j])
        uij = eij / T
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        s1 += w * uij
        s2 += w * uij^2
    end

    h1 = 3.0 * c[2] * c[3] / (c[1] * c[4])
    h2 = c[3]^3 / (c[1] * c[4]^2)
    q = [0.5 * d[i] * c[3] / c[4] for i in 1:n]

    (T=T, x=x, m=m, d=d, c=c, mbar=mbar, a=aa, b=bb,
     s1=s1, s2=s2, h1=h1, h2=h2, q=q)
end

_context(p) = _context(p.T, p.x, p.m, p.sigma, p.epsilon, p.kij)

function _horner(coeff, eta)
    v = coeff[end]
    derivative = zero(v + eta)
    for j in (length(coeff) - 1):-1:1
        derivative = derivative * eta + v
        v = v * eta + coeff[j]
    end
    v, derivative
end

# C1 and dC1/deta. The reciprocal corrects the printed A.11 misprint.
function _c_terms(ctx, eta)
    u = 1.0 - eta
    w = u * (2.0 - eta)
    f = (8.0 * eta - 2.0 * eta^2) / u^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) / w^2
    c1 = 1.0 / (1.0 + ctx.mbar * f + (1.0 - ctx.mbar) * g)
    fp = (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5
    gp = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) / w^3
    c2 = -c1^2 * (ctx.mbar * fp + (1.0 - ctx.mbar) * gp)
    c1, c2
end

# Dimensionless residual Helmholtz energy Ares/(N k_B T).
# Ratios of density-independent moments eliminate divisions by eta.
function _a_eta(ctx, eta)
    u = 1.0 - eta
    ahs = ctx.h1 * eta / u + ctx.h2 * eta / u^2 +
          (ctx.h2 - 1.0) * log1p(-eta)
    ahc = ctx.mbar * ahs
    for i in eachindex(ctx.x)
        q = ctx.q[i]
        gm1 = eta / u + 3.0 * q * eta / u^2 +
              2.0 * q^2 * eta^2 / u^3
        ahc -= ctx.x[i] * (ctx.m[i] - 1.0) * log1p(gm1)
    end

    i1, _ = _horner(ctx.a, eta)
    i2, _ = _horner(ctx.b, eta)
    c1, _ = _c_terms(ctx, eta)
    number_density = eta / ctx.c[4]
    adisp = -2.0 * PI * number_density * i1 * ctx.s1 -
            PI * number_density * ctx.mbar * c1 * i2 * ctx.s2
    ahc + adisp
end

# Analytical pressure, including the ideal contribution.
# This expression also supports Jet eta, yielding an exact dP/deta.
function _eos_eta(ctx, eta)
    u = 1.0 - eta
    zhs = eta / u + ctx.h1 * eta / u^2 +
          ctx.h2 * eta^2 * (3.0 - eta) / u^3
    zhc = ctx.mbar * zhs
    for i in eachindex(ctx.x)
        q = ctx.q[i]
        g = 1.0 / u + 3.0 * q * eta / u^2 +
            2.0 * q^2 * eta^2 / u^3
        gp = 1.0 / u^2 + 3.0 * q * (1.0 + eta) / u^3 +
             2.0 * q^2 * eta * (2.0 + eta) / u^4
        zhc -= ctx.x[i] * (ctx.m[i] - 1.0) * eta * gp / g
    end

    i1, di1 = _horner(ctx.a, eta)
    i2, di2 = _horner(ctx.b, eta)
    c1, c2 = _c_terms(ctx, eta)
    number_density = eta / ctx.c[4]
    zdisp = -2.0 * PI * number_density * ctx.s1 * (i1 + eta * di1) -
            PI * number_density * ctx.mbar * ctx.s2 *
            (c1 * (i2 + eta * di2) + c2 * eta * i2)
    z = 1.0 + zhc + zdisp
    rho = eta / (NUMBER_DENSITY_FACTOR * ctx.c[4])
    pressure = rho * R * ctx.T * z
    pressure, z
end

function _pressure_slope(ctx, eta)
    p, _ = _eos_eta(ctx, _seed(eta, Val(1), 1))
    p.d[1]
end

function _gibbs_reduced(ctx, eta)
    _, z = _eos_eta(ctx, eta)
    isfinite(z) && z > 0 || return NaN
    _a_eta(ctx, eta) + z - 1.0 - log(z)
end