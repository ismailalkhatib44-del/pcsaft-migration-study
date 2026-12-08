# Gross and Sadowski (2001), Table 1. Index j corresponds to power j-1.
const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
)

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(value)
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _parameters(m, sigma_A, epsilon_K, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter lengths must agree"))
    all(v -> v > 0.0, mm) &&
        all(v -> v > 0.0, ss) &&
        all(v -> v > 0.0, ee) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return (m=mm, sigma=ss, epsilon=ee, kij=kk, n=n)
end

function _composition(x, n)
    xx = _vector(x, "composition")
    length(xx) == n ||
        throw(ArgumentError("composition length must match component count"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions cannot be negative"))
    total = sum(xx)
    isfinite(total) && total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx ./ total
end

function _masses(mass, n)
    result = _vector(mass, "molar_mass_g_mol")
    length(result) == n && all(v -> v > 0.0, result) ||
        throw(ArgumentError("molar masses must be positive and match component count"))
    return result
end

# This internal function deliberately does not normalize x. Independent
# composition derivatives require the extension away from sum(x) = 1.
function _context(T, x, p)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:p.n]
    moments = [sum(x[i] * p.m[i] * d[i]^k for i in 1:p.n)
               for k in 0:3]
    mb = sum(x[i] * p.m[i] for i in 1:p.n)
    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    aa = [A0[j] + f1 * A1[j] + f2 * A2[j] for j in 1:7]
    bb = [B0[j] + f1 * B1[j] + f2 * B2[j] for j in 1:7]
    s1 = zero(T * x[1])
    s2 = zero(T * x[1])
    for i in 1:p.n, j in 1:p.n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2.0
        epsilonij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
                    (1.0 - p.kij[i, j])
        eT = epsilonij / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        s1 += weight * eT
        s2 += weight * eT^2
    end
    M0, M1, M2, M3 = moments
    return (
        d=d, mbar=mb, x=x, m=p.m, n=p.n, a=aa, b=bb, s1=s1, s2=s2,
        M3=M3, r2=M2 / M3,
        hs_a=3.0 * M1 * M2 / (M0 * M3),
        hs_b=M2^3 / (M0 * M3^2),
        c=(pi / 6.0) * NUMBER_DENSITY_FACTOR * M3
    )
end

function _polynomial_and_derivative(coeff, eta)
    value = coeff[7]
    deriv = zero(value + eta)
    for j in 6:-1:1
        deriv = deriv * eta + value
        value = value * eta + coeff[j]
    end
    return value, deriv
end

# Returns a = Ares/(RT) and total Z. The moment-ratio form of A.6
# removes all removable singularities at zero density.
function _az_eta(eta, c)
    u = 1.0 - eta
    hs = c.hs_a * eta / u + c.hs_b * eta / u^2 +
         (c.hs_b - 1.0) * log1p(-eta)
    zhs = c.hs_a * eta / u^2 +
          c.hs_b * eta * (1.0 + eta) / u^3 -
          (c.hs_b - 1.0) * eta / u
    hc = c.mbar * hs
    zhc = c.mbar * zhs
    for i in 1:c.n
        v = 1.5 * c.d[i] * c.r2
        w = 0.5 * c.d[i]^2 * c.r2^2
        gm1 = eta / u + v * eta / u^2 + w * eta^2 / u^3
        eta_dg = eta / u^2 + v * eta * (1.0 + eta) / u^3 +
                 w * eta^2 * (2.0 + eta) / u^4
        chain = c.x[i] * (c.m[i] - 1.0)
        hc -= chain * log1p(gm1)
        zhc -= chain * eta_dg / (1.0 + gm1)
    end

    I1, I1d = _polynomial_and_derivative(c.a, eta)
    I2, I2d = _polynomial_and_derivative(c.b, eta)
    f = (8.0 * eta - 2.0 * eta^2) / u^4
    h = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u^2 * (2.0 - eta)^2)
    fd = (8.0 + 20.0 * eta - 4.0 * eta^2) / u^5
    hd = (40.0 - 48.0 * eta + 12.0 * eta^2 + 2.0 * eta^3) /
         (u^3 * (2.0 - eta)^3)
    C1 = inv(1.0 + c.mbar * f + (1.0 - c.mbar) * h)
    C2 = -C1^2 * (c.mbar * fd + (1.0 - c.mbar) * hd)

    # Molecules per cubic angstrom, not molar density.
    number_density = (6.0 / pi) * eta / c.M3
    disp1 = -2.0 * pi * number_density * c.s1
    disp2 = -pi * number_density * c.mbar * c.s2
    disp = disp1 * I1 + disp2 * C1 * I2
    zdisp = disp1 * (I1 + eta * I1d) +
            disp2 * (C1 * (I2 + eta * I2d) + C2 * eta * I2)
    return hc + disp, 1.0 + zhc + zdisp
end

_az(rho, c) = _az_eta(rho * c.c, c)

# dP/drho divided by RT; an exact forward derivative of analytic Z.
function _slope(eta, c)
    _, z = _az_eta(D1(Float64(eta), 1.0), c)
    return z.v + eta * z.d
end

function _pressure_eta(T, eta, c)
    _, z = _az_eta(eta, c)
    return R * T * (eta / c.c) * z
end

function _gibbs_eta(eta, c)
    a, z = _az_eta(eta, c)
    z > 0.0 || return Inf
    return a + z - 1.0 - log(z)
end

# Reduced residual chemical potentials at fixed T and molecular volume.
# Differentiating A.4 also retains the explicit derivative of x_i(m_i-1),
# which is absent from the printed A.35.
function _chemical(T, eta, x, p, c)
    rho = eta / c.c
    a, z = _az_eta(eta, c)
    grad = zeros(p.n)
    for k in 1:p.n
        xd = [D1(x[j], j == k ? 1.0 : 0.0) for j in 1:p.n]
        ad, _ = _az(rho, _context(T, xd, p))
        grad[k] = ad.d
    end
    common = a + z - 1.0 - dot(x, grad)
    return (rho=rho, a=a, Z=z, mu=common .+ grad)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Homogeneous non-associating PC-SAFT at specified molar density.
Density may be zero. Negative calculated pressures are returned as
homogeneous EOS values; mechanical stability is reported separately.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("density must be a real number"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, p.n)
    c = _context(T, xx, p)
    eta = rho * c.c
    isfinite(eta) && eta < ETA_MAX ||
        throw(ArgumentError("density exceeds the allowed packing fraction"))
    a, z = _az_eta(eta, c)
    pressure = R * T * rho * z
    ok = all(isfinite, (a, z, pressure))
    return (
        P_Pa=pressure, Z=z, Ares_J_mol=R * T * a,
        converged=ok, packing_fraction=eta,
        mechanically_stable=ok && _slope(eta, c) >= 0.0
    )
end