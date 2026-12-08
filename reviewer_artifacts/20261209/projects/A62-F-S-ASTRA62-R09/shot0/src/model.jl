# Gross and Sadowski (2001), Table 1. Entries are ordered by
# increasing power of the packing fraction, starting with power zero.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891,
            -26.547362491, 97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259,
            21.419793629, -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728,
            -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485,
            -21.003576815, 26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390,
            -17.215471648, 192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530,
            20.642075974, -38.804430052, 93.626774077, -29.666905585)

# A pure fluid uses a zero-weight second slot with identical parameters.
struct Fluid
    n::Int
    m::NTuple{2,Float64}
    sigma::NTuple{2,Float64}
    energy::NTuple{2,Float64}
    k12::Float64
end

function _finite_number(v, label)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    a = Float64(v)
    isfinite(a) || throw(ArgumentError("$label must be finite"))
    return a
end

function _positive(v, label)
    a = _finite_number(v, label)
    a > 0.0 || throw(ArgumentError("$label must be positive"))
    return a
end

function _vector_check(v, n, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(v) == n || throw(DimensionMismatch("$label must have length $n"))
    return nothing
end

function _positive_pair(v, n, label)
    _vector_check(v, n, label)
    a = _positive(v[1], label)
    b = n == 2 ? _positive(v[2], label) : a
    return (a, b)
end

function _composition(x, n)
    _vector_check(x, n, "composition")
    x1 = _finite_number(x[1], "mole fraction")
    x2 = n == 2 ? _finite_number(x[2], "mole fraction") : 0.0
    (x1 >= 0.0 && x2 >= 0.0) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = x1 + x2
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return (x1 / total, x2 / total)
end

function _inputs(x, m, sigma_A, epsilon_K, kij)
    (m isa AbstractVector || m isa Tuple) ||
        throw(ArgumentError("m must be a vector"))
    n = length(m)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    mm = _positive_pair(m, n, "m")
    ss = _positive_pair(sigma_A, n, "sigma_A")
    ee = _positive_pair(epsilon_K, n, "epsilon_K")
    xx = _composition(x, n)
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    for i in 1:n
        abs(_finite_number(kij[i,i], "kij diagonal")) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
    end
    k = 0.0
    if n == 2
        k1 = _finite_number(kij[1,2], "kij")
        k2 = _finite_number(kij[2,1], "kij")
        isapprox(k1, k2; atol=1.0e-12, rtol=1.0e-12) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5 * (k1 + k2)
    end
    return Fluid(n, mm, ss, ee, k), xx
end

# Coefficients that are independent of density at fixed T and x.
# Generic scalar arithmetic also permits complex-step differentiation.
function _mix(fl::Fluid, T, x)
    m1, m2 = fl.m
    s1, s2 = fl.sigma
    e1, e2 = fl.energy
    x1, x2 = x
    w1 = x1 * m1
    w2 = x2 * m2
    mb = w1 + w2

    d1 = s1 * (1.0 - 0.12 * exp(-3.0 * e1 / T))
    d2 = s2 * (1.0 - 0.12 * exp(-3.0 * e2 / T))
    M1 = w1 * d1 + w2 * d2
    M2 = w1 * d1^2 + w2 * d2^2
    M3 = w1 * d1^3 + w2 * d2^3
    b = (pi / 6.0) * NUMBER_FACTOR * M3

    # A.6 and A.7 after factoring out the packing fraction.
    h1 = 3.0 * M1 * M2 / M3
    h2 = M2^3 / M3^2
    q1 = 0.5 * d1 * M2 / M3
    q2 = 0.5 * d2 * M2 / M3
    chain1 = x1 * (m1 - 1.0)
    chain2 = x2 * (m2 - 1.0)

    # A.12-A.15. Both orders of the unlike pair are included.
    s12 = 0.5 * (s1 + s2)
    e12 = sqrt(e1 * e2) * (1.0 - fl.k12)
    p11 = w1^2 * s1^3
    p22 = w2^2 * s2^3
    p12 = 2.0 * w1 * w2 * s12^3
    mix1 = (p11 * e1 + p22 * e2 + p12 * e12) / T
    mix2 = (p11 * e1^2 + p22 * e2^2 + p12 * e12^2) / T^2
    disp1 = 12.0 * mix1 / M3
    disp2 = 6.0 * mb * mix2 / M3

    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    ac = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bc = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    return (b=b, mb=mb, h1=h1, h2=h2, q1=q1, q2=q2,
            chain1=chain1, chain2=chain2, disp1=disp1, disp2=disp2,
            ac=ac, bc=bc)
end

# Horner evaluation of I and d(eta*I)/deta.
@inline function _integral(c, eta)
    value = c[7] + zero(eta)
    weighted = 7.0 * value
    for i in 6:-1:1
        value = value * eta + c[i]
        weighted = weighted * eta + i * c[i]
    end
    return value, weighted
end

# A.11 and A.31.
@inline function _compressibility(mb, eta)
    u = 1.0 - eta
    v = u * (2.0 - eta)
    a = eta * (8.0 - 2.0 * eta) / u^4
    b = eta * (20.0 + eta * (-27.0 + eta * (12.0 - 2.0 * eta))) / v^2
    C = inv(1.0 + mb * a + (1.0 - mb) * b)
    da = (8.0 + eta * (20.0 - 4.0 * eta)) / u^5
    db = (40.0 + eta * (-48.0 + eta * (12.0 + 2.0 * eta))) / v^3
    dC = -C^2 * (mb * da + (1.0 - mb) * db)
    return C, dC
end

@inline _logone(v::Real) = log1p(v)
@inline _logone(v::Complex) = log(one(v) + v)

# Dimensionless residual molar Helmholtz energy Ares/(RT).
# For contact parameter q, g_ii = (1+q*t)(1+2q*t)/(1-eta),
# where t = eta/(1-eta). Combining its logarithm with A.6
# removes density divisions and preserves the zero-density limit.
@inline function _alpha(c, eta)
    u = inv(1.0 - eta)
    t = eta * u
    l = _logone(-eta)
    v1 = c.q1 * t
    v2 = c.q2 * t
    hc = c.h1 * t + c.h2 * (t * u + l) - l
    hc -= c.chain1 * (_logone(v1) + _logone(2.0 * v1))
    hc -= c.chain2 * (_logone(v2) + _logone(2.0 * v2))
    I1, _ = _integral(c.ac, eta)
    I2, _ = _integral(c.bc, eta)
    C, _ = _compressibility(c.mb, eta)
    return hc - eta * (c.disp1 * I1 + c.disp2 * C * I2)
end

@inline function _contact_z(v)
    return v / (1.0 + v) + 2.0 * v / (1.0 + 2.0 * v)
end

# Analytic eta*d(alpha)/d(eta), including both dispersion orders.
@inline function _zres(c, eta)
    u = inv(1.0 - eta)
    t = eta * u
    hc = t + c.h1 * t * u + c.h2 * (t * u * (1.0 + 2.0 * t) - t)
    hc -= u * (c.chain1 * _contact_z(c.q1 * t) +
               c.chain2 * _contact_z(c.q2 * t))
    _, J1 = _integral(c.ac, eta)
    I2, J2 = _integral(c.bc, eta)
    C, dC = _compressibility(c.mb, eta)
    return hc - eta * (c.disp1 * J1 +
                       c.disp2 * (C * J2 + eta * dC * I2))
end

@inline _z(c, eta) = 1.0 + _zres(c, eta)
@inline _reduced_pressure(c, eta) = eta * _z(c, eta)

# dP/drho divided by RT. The complex perturbation represents
# differentiation with respect to log density.
@inline function _slope(c, eta)
    z = _z(c, complex(eta, CS * eta))
    return real(z) + imag(z) / CS
end

# The independent binary composition derivative is along (1,-1).
# Density is held fixed, including when differentiating eta itself.
function _composition_derivatives(fl, T, x, rho)
    fl.n == 1 && return (0.0, 0.0)
    xc = (complex(x[1], CS), complex(x[2], -CS))
    c = _mix(fl, T, xc)
    eta = rho * c.b
    ax = imag(_alpha(c, eta)) / CS
    zx = imag(_zres(c, eta)) / CS
    return ax, zx
end

function _temperature_derivative(fl, T, x, rho)
    c = _mix(fl, complex(T, CS * T), x)
    return imag(_alpha(c, rho * c.b)) / CS
end