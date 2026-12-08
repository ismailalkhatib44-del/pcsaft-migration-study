# Gross and Sadowski (2001), Table 1, with the extra digits and
# second-integral row multipliers from the original PERTPAR routine.
const A_COEFF = (
    ( 0.91056314451539,  -0.30840169182720, -0.09061483509767),
    ( 0.63612814494991,   0.18605311591713,  0.45278428063920),
    ( 2.68613478913903,  -2.50300472586548,  0.59627007280101),
    (-26.5473624914884,  21.4197936296668,  -1.72418291311787),
    ( 97.7592087835073, -65.2558853303492,  -4.13021125311661),
    (-159.591540865600,  83.3186804808856,  13.7766318697211),
    ( 91.2977740839123, -33.7469229297323,  -8.67284703679646)
)

const B_COEFF = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2.0 * 1.11913959304690, 2.0 * 0.34975477607218,
     -2.0 * 0.12787874908050),
    (-3.0 * 1.33419498282114, 3.0 * 1.29752244631769,
     -3.0 * 3.05195205099107),
    (-4.0 * 5.25089420371162, -4.0 * 4.30386791194303,
     4.0 * 5.16051899359931),
    (5.0 * 5.37112827253230, 5.0 * 38.5344528930499,
     -5.0 * 7.76088601041257),
    (6.0 * 34.4252230677698, -6.0 * 26.9710769414608,
     6.0 * 15.6044623461691),
    (-7.0 * 50.8003365888685, -7.0 * 23.6010990650801,
     -7.0 * 4.23812936930675)
)

# A pure fluid uses a zero-fraction copy of its component internally.
# This gives both public interfaces the same thermodynamic kernel.
struct Fluid
    n::Int
    m::NTuple{2,Float64}
    sigma::NTuple{2,Float64}
    epsilon::NTuple{2,Float64}
    kij::Float64
end

function _finite_number(a, name)
    a isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(a)
    isfinite(v) || throw(ArgumentError("$name must be finite"))
    v
end

function _positive(a, name)
    v = _finite_number(a, name)
    v > 0.0 || throw(ArgumentError("$name must be positive"))
    v
end

function _check_vector(a, n, name)
    (a isa AbstractVector || a isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    length(a) == n ||
        throw(DimensionMismatch("$name must have $n entries"))
end

function _positive_pair(a, n, name)
    _check_vector(a, n, name)
    first_value = _positive(a[1], "$name[1]")
    second_value = n == 1 ? first_value : _positive(a[2], "$name[2]")
    (first_value, second_value)
end

function _fluid(m, sigma_A, epsilon_K, kij)
    (m isa AbstractVector || m isa Tuple) ||
        throw(ArgumentError("m must be a vector"))
    n = length(m)
    n in (1, 2) ||
        throw(DimensionMismatch("one or two components are required"))
    ms = _positive_pair(m, n, "m")
    ds = _positive_pair(sigma_A, n, "sigma_A")
    es = _positive_pair(epsilon_K, n, "epsilon_K")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    for i in 1:n
        _finite_number(kij[i, i], "kij diagonal") == 0.0 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end

    k = 0.0
    if n == 2
        k12 = _finite_number(kij[1, 2], "kij[1,2]")
        k21 = _finite_number(kij[2, 1], "kij[2,1]")
        isapprox(k12, k21; atol=1.0e-14, rtol=1.0e-13) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5 * (k12 + k21)
    end
    Fluid(n, ms, ds, es, k)
end

function _composition(x, n)
    _check_vector(x, n, "composition")
    x1 = _finite_number(x[1], "x[1]")
    x2 = n == 1 ? 0.0 : _finite_number(x[2], "x[2]")
    (0.0 <= x1 <= 1.0 && 0.0 <= x2 <= 1.0) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    total = x1 + x2
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    (x1 / total, x2 / total)
end

@inline function _coefficients(table, mbar)
    u = 1.0 - inv(mbar)
    v = u * (1.0 - 2.0 / mbar)
    ntuple(i -> table[i][1] + u * table[i][2] + v * table[i][3], 7)
end

@inline function _polynomial(c, e)
    z = c[7] * e + c[6]
    z = z * e + c[5]
    z = z * e + c[4]
    z = z * e + c[3]
    z = z * e + c[2]
    z * e + c[1]
end

# Mj = sum_i x_i m_i d_i^j, so that eta = b*rho_mol_m3.
# T and mole fractions may carry differentiation directions.
function _mixture(T, x, f::Fluid)
    m1, m2 = f.m
    s1, s2 = f.sigma
    e1, e2 = f.epsilon
    x1, x2 = x

    d1 = s1 * (1.0 - 0.12 * exp((-3.0 * e1) / T))
    d2 = s2 * (1.0 - 0.12 * exp((-3.0 * e2) / T))
    u1 = x1 * m1
    u2 = x2 * m2

    M0 = u1 + u2
    M1 = u1 * d1 + u2 * d2
    M2 = u1 * _square(d1) + u2 * _square(d2)
    M3 = u1 * _cube(d1) + u2 * _cube(d2)

    # Lorentz-Berthelot combining rules, A.12-A.15.
    s12 = 0.5 * (s1 + s2)
    e12 = (1.0 - f.kij) * sqrt(e1 * e2)
    a11 = u1 * u1 * _cube(s1)
    a22 = u2 * u2 * _cube(s2)
    a12 = 2.0 * u1 * u2 * _cube(s12)
    t11 = e1 / T
    t22 = e2 / T
    t12 = e12 / T
    order1 = a11 * t11 + a12 * t12 + a22 * t22
    order2 = a11 * _square(t11) + a12 * _square(t12) +
             a22 * _square(t22)

    # Density-independent ratios remove the removable zero-density
    # singularities of the original hard-sphere expression.
    alpha = 3.0 * M1 * M2 / M3
    beta = _cube(M2) / _square(M3)
    c1 = 0.5 * d1 * M2 / M3
    c2 = 0.5 * d2 * M2 / M3

    (b = PACKING_FACTOR * M3,
     mbar = M0,
     alpha = alpha,
     beta = beta,
     c1 = c1,
     c2 = c2,
     w1 = x1 * (1.0 - m1),
     w2 = x2 * (1.0 - m2),
     first = -12.0 * order1 / M3,
     second = -6.0 * M0 * order2 / M3,
     ac = _coefficients(A_COEFF, M0),
     bc = _coefficients(B_COEFF, M0))
end

@inline function _contact_log(c, eta, logq)
    # g_ii = (1 + u)(1 + 2u)/(1-eta), u = c*eta/(1-eta).
    log1p((c - 1.0) * eta) +
    log1p((2.0 * c - 1.0) * eta) - 3.0 * logq
end

@inline function _correction(mbar, eta, iq)
    # Reciprocal required by A.11, equations 13 and 25, and PERTPAR.
    iq2 = iq * iq
    f1 = eta * (8.0 - 2.0 * eta) * iq2 * iq2
    f2 = eta * (20.0 + eta * (-27.0 + eta * (12.0 - 2.0 * eta))) *
         iq2 * _square(inv(2.0 - eta))
    inv(1.0 + mbar * f1 + (1.0 - mbar) * f2)
end

# Dimensionless residual molar Helmholtz energy Ares/(RT).
# All other properties are derivatives of this expression.
@inline function _helmholtz(p, eta)
    iq = inv(1.0 - eta)
    logq = log1p(-eta)

    hs = p.alpha * eta * iq + p.beta * eta * iq * iq +
         (p.beta - p.mbar) * logq
    chain = p.w1 * _contact_log(p.c1, eta, logq) +
            p.w2 * _contact_log(p.c2, eta, logq)

    I1 = _polynomial(p.ac, eta)
    I2 = _polynomial(p.bc, eta)
    correction = _correction(p.mbar, eta, iq)
    dispersion = eta * (p.first * I1 + p.second * correction * I2)

    hs + chain + dispersion
end

# Density direction rho -> rho*(1+t). The two derivatives are
# rho*a_rho and rho^2*a_rhorho, respectively.
@inline function _mechanical(p, eta::Float64)
    a = _helmholtz(p, Jet(eta, eta, 0.0))
    Z = 1.0 + a.d
    slope = 1.0 + 2.0 * a.d + a.dd
    (a = a.value, Z = Z, slope = slope)
end

@inline function _check_eta(eta)
    isfinite(eta) && 0.0 <= eta <= MAX_ETA ||
        throw(DomainError(eta, "packing fraction exceeds the physical domain"))
end

function _checked_mixture(T, x, f)
    p = _mixture(T, x, f)
    isfinite(p.b) && p.b > 0.0 ||
        throw(DomainError(p.b, "invalid molecular packing volume"))
    p
end

# Derivative in the binary direction (dx1,dx2) = (1,-1),
# holding molar density fixed. The formula extends to endpoints.
function _composition_derivatives(T, x, f, p, eta)
    if f.n == 1
        return (ax = 0.0, axx = 0.0, cross = 0.0)
    end
    xj = (Jet(x[1], 1.0, 0.0), Jet(x[2], -1.0, 0.0))
    px = _mixture(T, xj, f)
    ex = Jet(eta, eta * px.b.d / p.b, 0.0)
    a_x = _helmholtz(px, ex)

    # Polarization of the second derivative gives rho*a_rho,x.
    a_r = _helmholtz(p, Jet(eta, eta, 0.0))
    a_both = _helmholtz(px, ex * Jet(1.0, 1.0, 0.0))
    cross = 0.5 * (a_both.dd - a_r.dd - a_x.dd)
    (ax = a_x.d, axx = a_x.dd, cross = cross)
end

function _temperature_derivative(T, x, f, rho)
    pT = _mixture(Jet(T, 1.0, 0.0), x, f)
    _helmholtz(pT, rho * pT.b).d
end