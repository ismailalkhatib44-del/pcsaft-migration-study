# Gross and Sadowski (2001), Table 1. Indices here are polynomial degree + 1.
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

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    energy1::Matrix{Float64}
    energy2::Matrix{Float64}
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real scalar"))
    t = Float64(v)
    isfinite(t) && t > 0.0 ||
        throw(DomainError(v, "$name must be finite and positive"))
    return t
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    a = Float64.(collect(v))
    all(isfinite, a) ||
        throw(ArgumentError("$name must contain only finite numbers"))
    return a
end

function _composition(x, n)
    a = _vector(x, "composition")
    length(a) == n ||
        throw(ArgumentError("composition length does not match component parameters"))
    all(t -> t >= 0.0, a) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(a)
    isfinite(s) && s > 0.0 && abs(s - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    return a ./ s
end

function _masses(v, n)
    a = _vector(v, "molar_mass_g_mol")
    length(a) == n ||
        throw(ArgumentError("molar mass vector has the wrong length"))
    all(t -> t > 0.0, a) ||
        throw(ArgumentError("molar masses must be positive"))
    return a
end

function _model(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    (n == 1 || n == 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter vectors must have equal lengths"))
    all(t -> t > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(t -> t > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(t -> t >= 0.0, ee) ||
        throw(ArgumentError("energy parameters must be nonnegative"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    k = Matrix{Float64}(kij)
    all(isfinite, k) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(k[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in 1:n
            abs(k[i, j] - k[j, i]) <=
                1.0e-12 * max(1.0, abs(k[i, j]), abs(k[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    e1 = zeros(n, n)
    e2 = zeros(n, n)
    for i in 1:n, j in 1:n
        kk = i == j ? 0.0 : 0.5 * (k[i, j] + k[j, i])
        sij = 0.5 * (ss[i] + ss[j])
        eij = sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - kk)
        common = mm[i] * mm[j] * sij^3
        e1[i, j] = common * eij
        e2[i, j] = common * eij^2
    end
    all(isfinite, e1) && all(isfinite, e2) ||
        throw(ArgumentError("parameters overflow Float64 mixing coefficients"))
    return Model(mm, ss, ee, e1, e2)
end

function _pure_model(p::Model, i)
    return Model(
        [p.m[i]], [p.sigma[i]], [p.epsilon[i]],
        reshape([p.energy1[i, i]], 1, 1),
        reshape([p.energy2[i, i]], 1, 1)
    )
end

# Helmholtz energy a = Ares/(R*T), and the full compressibility factor.
# rho is mol/m3; internal number density is molecules/angstrom^3.
# T, rho, or composition entries may carry an internal first derivative.
function _core(T, rho, x, p::Model)
    n = length(p.m)
    seed = T + rho + x[1]
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    q0 = zero(seed)
    q1 = zero(seed)
    q2 = zero(seed)
    q3 = zero(seed)
    for i in 1:n
        w = x[i] * p.m[i]
        q0 += w
        q1 += w * d[i]
        q2 += w * d[i]^2
        q3 += w * d[i]^3
    end
    number_density = NUMBER_DENSITY_FACTOR * rho
    c = (pi / 6.0) * number_density
    eta = c * q3
    ev = _value(eta)
    isfinite(ev) && 0.0 <= ev < ETA_LIMIT ||
        throw(DomainError(ev, "packing fraction must lie in [0, pi/(3*sqrt(2)))"))
    u = 1.0 - eta
    z2 = c * q2

    # Algebraic rearrangement of A.6, finite at rho=0 and accurate at low rho.
    ratio12 = q1 * q2 / (q0 * q3)
    ratio222 = q2^3 / (q0 * q3^2)
    ahs = 3.0 * eta * ratio12 / u +
          eta * ratio222 / u^2 +
          (ratio222 - 1.0) * log1p(-eta)

    zhs = eta / u +
          3.0 * c * q1 * q2 / (q0 * u^2) +
          c^2 * q2^3 * (3.0 - eta) / (q0 * u^3)

    chain = zero(seed)
    zchain = zero(seed)
    for i in 1:n
        h = 0.5 * d[i]
        gm1 = eta / u + 3.0 * h * z2 / u^2 +
              2.0 * h^2 * z2^2 / u^3
        g = 1.0 + gm1
        rhog = eta / u^2 +
               h * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
               h^2 * (4.0 * z2^2 / u^3 + 6.0 * z2^2 * eta / u^4)
        w = x[i] * (p.m[i] - 1.0)
        chain += w * log1p(gm1)
        zchain += w * rhog / g
    end
    ahc = q0 * ahs - chain
    zhc = q0 * zhs - zchain

    f1 = (q0 - 1.0) / q0
    f2 = (q0 - 1.0) * (q0 - 2.0) / q0^2
    i1 = zero(seed)
    i2 = zero(seed)
    j1 = zero(seed)
    j2 = zero(seed)
    for k in 7:-1:1
        aa = A0[k] + f1 * A1[k] + f2 * A2[k]
        bb = B0[k] + f1 * B1[k] + f2 * B2[k]
        i1 = i1 * eta + aa
        i2 = i2 * eta + bb
        # j1 and j2 are derivatives of eta*I with respect to eta.
        j1 = j1 * eta + k * aa
        j2 = j2 * eta + k * bb
    end

    aa = (8.0 * eta - 2.0 * eta^2) / u^4
    bb = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (u * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + q0 * aa + (1.0 - q0) * bb)
    da = (8.0 + 20.0 * eta - 4.0 * eta^2) / u^5
    db = (40.0 - 48.0 * eta + 12.0 * eta^2 + 2.0 * eta^3) /
         (u * (2.0 - eta))^3
    c2 = -c1^2 * (q0 * da + (1.0 - q0) * db)

    s1 = zero(seed)
    s2 = zero(seed)
    for i in 1:n, j in 1:n
        w = x[i] * x[j]
        s1 += w * p.energy1[i, j]
        s2 += w * p.energy2[i, j]
    end
    s1 = s1 / T
    s2 = s2 / T^2

    adisp = -2.0 * pi * number_density * i1 * s1 -
            pi * number_density * q0 * c1 * i2 * s2
    zdisp = -2.0 * pi * number_density * j1 * s1 -
            pi * number_density * q0 * (c1 * j2 + c2 * eta * i2) * s2

    return (a=ahc + adisp, Z=1.0 + zhc + zdisp,
            eta=eta, ahc=ahc, adisp=adisp)
end

function _eta_factor(T, x, p)
    s = 0.0
    for i in eachindex(p.m)
        d = p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        s += x[i] * p.m[i] * d^3
    end
    c = (pi / 6.0) * NUMBER_DENSITY_FACTOR * s
    isfinite(c) && c > 0.0 ||
        throw(DomainError(c, "invalid density-to-packing-fraction conversion"))
    return c
end

# Residual chemical potentials at fixed T,V, divided by R*T.
# For a binary, da/dx along (x1,x2) -> (x1+h,x2-h) is sufficient:
# mu1res = a + Z - 1 + x2*da/dx, mu2res = a + Z - 1 - x1*da/dx.
# Differentiating the energy includes the explicit bond-weight derivative,
# which is absent from the printed equation A.35.
function _chemical(T, rho, x, p)
    s = _core(T, rho, x, p)
    common = s.a + s.Z - 1.0
    if length(x) == 1
        return s, [common]
    end
    xd = [D1(x[1], 1.0), D1(x[2], -1.0)]
    derivative = _core(T, rho, xd, p).a.d
    return s, [common + x[2] * derivative, common - x[1] * derivative]
end

function _pressure_slope(T, rho, x, p)
    s = _core(T, D1(rho, 1.0), x, p)
    return R * T * (s.Z.v + rho * s.Z.d)
end