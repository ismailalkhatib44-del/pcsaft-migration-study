# Gross and Sadowski (2001), Table 1.
# Entries run from power zero through power six.
const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891,
    -26.547362491, 97.759208784, -159.59154087, 91.297774084
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259,
    21.419793629, -65.255885330, 83.318680481, -33.746922930
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728,
    -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485,
    -21.003576815, 26.855641363, 206.55133841, -355.60235612
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390,
    -17.215471648, 192.67226447, -161.82646165, -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530,
    20.642075974, -38.804430052, 93.626774077, -29.666905585
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    sigma3::Matrix{Float64}
    epsilonmix::Matrix{Float64}
end

function _real_number(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    result = Float64(value)
    isfinite(result) || throw(ArgumentError("$name must be finite"))
    return result
end

function _positive(value, name)
    result = _real_number(value, name)
    result > 0.0 || throw(DomainError(result, "$name must be positive"))
    return result
end

function _nonnegative(value, name)
    result = _real_number(value, name)
    result >= 0.0 || throw(DomainError(result, "$name must be nonnegative"))
    return result
end

function _vector(values, name)
    if !(values isa AbstractVector || values isa Tuple)
        throw(ArgumentError("$name must be a vector or tuple"))
    end
    return [_real_number(v, name) for v in values]
end

function _parameters(m, sigma_A, epsilon_K, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("parameter vector dimensions must agree"))
    all(v -> v > 0.0, mm) ||
        throw(DomainError(mm, "segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(DomainError(ss, "segment diameters must be positive"))
    all(v -> v > 0.0, ee) ||
        throw(DomainError(ee, "energy parameters must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij dimensions must match component count"))
    kk = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        kk[i, j] = _real_number(kij[i, j], "kij")
    end
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            meanvalue = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = meanvalue
            kk[j, i] = meanvalue
        end
    end
    s3 = Matrix{Float64}(undef, n, n)
    em = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        s3[i, j] = (0.5 * ss[i] + 0.5 * ss[j])^3
        em[i, j] = sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - kk[i, j])
    end
    all(isfinite, s3) && all(isfinite, em) ||
        throw(DomainError((ss, ee), "mixed parameters overflow Float64"))
    return Parameters(mm, ss, ee, s3, em)
end

function _composition(x, n)
    xx = _vector(x, "composition")
    length(xx) == n ||
        throw(ArgumentError("composition dimension must match component count"))
    all(v -> v >= 0.0, xx) ||
        throw(DomainError(xx, "mole fractions must be nonnegative"))
    total = sum(xx)
    total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    return xx ./ total
end

function _masses(masses, n)
    result = _vector(masses, "molar_mass_g_mol")
    length(result) == n ||
        throw(ArgumentError("molar-mass dimension must match component count"))
    all(v -> v > 0.0, result) ||
        throw(DomainError(result, "molar masses must be positive"))
    return result
end

function _component(p::Parameters, i)
    return _parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

# This internal function deliberately does not normalize x.
# A.33 requires independent mole-fraction partial derivatives.
function _moments(T, x, p::Parameters)
    d = [
        p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        for i in eachindex(p.m)
    ]
    z = zero(T + x[1])
    mb = z
    c0 = z
    c1 = z
    c2 = z
    c3 = z
    for i in eachindex(p.m)
        w = x[i] * p.m[i]
        mb += w
        c0 += w
        c1 += w * d[i]
        c2 += w * d[i]^2
        c3 += w * d[i]^3
    end
    factor = pi / 6.0
    return (
        mb = mb,
        c0 = factor * c0,
        c1 = factor * c1,
        c2 = factor * c2,
        c3 = factor * c3,
        d = d
    )
end

# r is molecular number density in angstrom^-3.
# Arithmetic is analytic in T, r, and independent x, allowing complex steps.
function _helmholtz(T, r, x, p::Parameters)
    moments = _moments(T, x, p)
    mb = moments.mb
    eta = r * moments.c3
    zeta2 = r * moments.c2
    u = 1.0 - eta
    u2 = u * u
    u3 = u2 * u
    u4 = u3 * u

    # Density-free moment ratios remove all 0/0 terms from A.6 and A.26.
    ell = 3.0 * (moments.c1 / moments.c0) *
                (moments.c2 / moments.c3)
    qratio = (moments.c2 / moments.c0) *
             (moments.c2 / moments.c3)^2
    ahs = ell * eta / u +
          qratio * eta / u2 +
          (qratio - 1.0) * log1p(-eta)
    zhs = eta / u +
          ell * eta / u2 +
          qratio * eta^2 * (3.0 - eta) / u3

    ahc = mb * ahs
    zhc = mb * zhs
    for i in eachindex(p.m)
        D = 0.5 * moments.d[i]
        gm1 = eta / u +
              3.0 * D * zeta2 / u2 +
              2.0 * D^2 * zeta2^2 / u3
        rg_r = eta / u2 +
               D * (3.0 * zeta2 / u2 + 6.0 * zeta2 * eta / u3) +
               D^2 * (4.0 * zeta2^2 / u3 +
                      6.0 * zeta2^2 * eta / u4)
        w = x[i] * (p.m[i] - 1.0)
        ahc -= w * log1p(gm1)
        zhc -= w * rg_r / (1.0 + gm1)
    end

    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    I1 = zero(eta + mb)
    I2 = zero(eta + mb)
    I1eta = zero(eta + mb)
    I2eta = zero(eta + mb)
    for j in 7:-1:1
        aj = A0[j] + f1 * A1[j] + f2 * A2[j]
        bj = B0[j] + f1 * B1[j] + f2 * B2[j]
        I1eta = I1eta * eta + I1
        I2eta = I2eta * eta + I2
        I1 = I1 * eta + aj
        I2 = I2 * eta + bj
    end

    two_minus_eta = 2.0 - eta
    fA = (8.0 * eta - 2.0 * eta^2) / u4
    fB = (20.0 * eta - 27.0 * eta^2 +
          12.0 * eta^3 - 2.0 * eta^4) /
         (u2 * two_minus_eta^2)
    C1 = inv(1.0 + mb * fA + (1.0 - mb) * fB)
    fAeta = (-4.0 * eta^2 + 20.0 * eta + 8.0) / (u4 * u)
    fBeta = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
            (u3 * two_minus_eta^3)
    C2 = -C1^2 * (mb * fAeta + (1.0 - mb) * fBeta)

    S1 = zero(T + eta + mb)
    S2 = zero(T + eta + mb)
    for i in eachindex(p.m), j in eachindex(p.m)
        weight = x[i] * x[j] * p.m[i] * p.m[j] * p.sigma3[i, j]
        eT = p.epsilonmix[i, j] / T
        S1 += weight * eT
        S2 += weight * eT^2
    end

    adisp = -2.0 * pi * r * I1 * S1 -
             pi * r * mb * C1 * I2 * S2
    zdisp = -2.0 * pi * r * (I1 + eta * I1eta) * S1 -
             pi * r * mb *
             (C1 * (I2 + eta * I2eta) + C2 * eta * I2) * S2

    return (a = ahc + adisp, Z = 1.0 + zhc + zdisp, eta = eta)
end

function _lnphi(T, rho, x, p,
                q = _helmholtz(T, rho * NUMBER_DENSITY_FACTOR, x, p))
    q.Z > 0.0 && isfinite(q.Z) ||
        throw(DomainError(q.Z, "fugacity requires positive finite Z"))
    n = length(x)
    grad = zeros(n)
    xc = ComplexF64.(x)
    r = rho * NUMBER_DENSITY_FACTOR
    for i in 1:n
        xc[i] = complex(x[i], COMPLEX_STEP)
        grad[i] = imag(_helmholtz(T, r, xc, p).a) / COMPLEX_STEP
        xc[i] = complex(x[i], 0.0)
    end
    correction = sum(x .* grad)
    common = q.a + q.Z - 1.0 - log(q.Z) - correction
    return [common + grad[i] for i in 1:n]
end

_gibbs_reduced(q) = q.a + q.Z - 1.0 - log(q.Z)
_maxabs(values) = maximum(abs, values)