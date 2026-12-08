# Gross and Sadowski (2001), Table 1. Each tuple holds coefficients
# multiplying 1, (mbar-1)/mbar, and (mbar-1)(mbar-2)/mbar^2.
const A_COEFF = (
    (   0.9105631445,  -0.3084016918, -0.0906148351),
    (   0.6361281449,   0.1860531159,  0.4527842806),
    (   2.6861347891,  -2.5030047259,  0.5962700728),
    ( -26.547362491,   21.419793629,  -1.7241829131),
    (  97.759208784,  -65.255885330,  -4.1302112531),
    (-159.59154087,    83.318680481,  13.776631870),
    (  91.297774084,  -33.746922930,  -8.6728470368)
)

const B_COEFF = (
    (   0.7240946941,  -0.5755498075,   0.0976883116),
    (   2.2382791861,   0.6995095521,  -0.2557574982),
    (  -4.0025849485,   3.8925673390,  -9.1558561530),
    ( -21.003576815,  -17.215471648,   20.642075974),
    (  26.855641363,  192.67226447,   -38.804430052),
    ( 206.55133841,  -161.82646165,    93.626774077),
    (-355.60235612,  -165.20769346,   -29.666905585)
)

struct Parameters
    m::NTuple{2,Float64}
    sigma::NTuple{2,Float64}
    epsilon::NTuple{2,Float64}
    kij::Float64
end

function _finite_number(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    f = Float64(v)
    isfinite(f) || throw(ArgumentError("$name must be finite"))
    return f
end

function _positive_number(v, name)
    f = _finite_number(v, name)
    f > 0.0 || throw(ArgumentError("$name must be positive"))
    return f
end

function _vector_check(v, n, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    length(v) == n ||
        throw(DimensionMismatch("$name must have $n entries"))
    return nothing
end

function _positive_vector(v, n, name)
    _vector_check(v, n, name)
    a = _positive_number(v[1], name)
    b = n == 1 ? a : _positive_number(v[2], name)
    return (a, b)
end

function _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive_number(T_K, "temperature")
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("composition must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(DimensionMismatch("one or two components are required"))
    x1 = _finite_number(x[1], "mole fraction")
    x2 = n == 1 ? 0.0 : _finite_number(x[2], "mole fraction")
    (0.0 <= x1 <= 1.0 && 0.0 <= x2 <= 1.0) ||
        throw(ArgumentError("mole fractions must be in [0,1]"))
    total = x1 + x2
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx = (x1/total, x2/total)

    mm = _positive_vector(m, n, "segment number")
    ss = _positive_vector(sigma_A, n, "segment diameter")
    ee = _positive_vector(epsilon_K, n, "segment energy in K")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    for i in 1:n
        abs(_finite_number(kij[i,i], "kij diagonal")) <= 1.0e-14 ||
            throw(ArgumentError("kij must have zero diagonal"))
    end
    k = 0.0
    if n == 2
        k12 = _finite_number(kij[1,2], "kij")
        k21 = _finite_number(kij[2,1], "kij")
        isapprox(k12, k21; rtol=1.0e-12, atol=1.0e-14) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5*(k12 + k21)
    end
    return T, xx, Parameters(mm, ss, ee, k), n
end

@inline function _coefficients(table, mbar)
    f = (mbar - 1.0) / mbar
    h = f * (mbar - 2.0) / mbar
    return ntuple(i -> table[i][1] + f*table[i][2] + h*table[i][3], 7)
end

# All density-independent quantities for an isotherm and composition.
# The two-slot representation pads pure fluids with a zero weight.
# T and x can also carry a complex-step perturbation.
function _mixture(T, x, par::Parameters)
    m1, m2 = par.m
    s1, s2 = par.sigma
    e1, e2 = par.epsilon
    w1 = x[1]*m1
    w2 = x[2]*m2
    mbar = w1 + w2

    d1 = s1 * (1.0 - 0.12*exp(-3.0*e1/T))
    d2 = s2 * (1.0 - 0.12*exp(-3.0*e2/T))
    M1 = w1*d1 + w2*d2
    M2 = w1*d1^2 + w2*d2^2
    M3 = w1*d1^3 + w2*d2^3

    # eta = b*rho_mol_m3. Ratios of moments remove dilute-limit
    # divisions by density from the hard-sphere free energy.
    b = (pi/6.0) * NUMBER_FACTOR * M3
    u = M1*M2 / (mbar*M3)
    v = M2^3 / (mbar*M3^2)
    h1 = 0.5*d1*M2/M3
    h2 = 0.5*d2*M2/M3
    c1 = x[1]*(m1 - 1.0)
    c2 = x[2]*(m2 - 1.0)

    s12 = 0.5*(s1 + s2)
    e12 = sqrt(e1*e2)*(1.0 - par.kij)
    q11 = w1^2 * s1^3
    q22 = w2^2 * s2^3
    q12 = 2.0*w1*w2*s12^3
    S1 = (q11*e1 + q12*e12 + q22*e2) / T
    S2 = (q11*e1^2 + q12*e12^2 + q22*e2^2) / T^2

    # In the dispersion expressions substitute pi*rho_number = 6*eta/M3.
    pref1 = 12.0*S1/M3
    pref2 = 6.0*mbar*S2/M3
    ac = _coefficients(A_COEFF, mbar)
    bc = _coefficients(B_COEFF, mbar)

    return (b=b, mbar=mbar, u=u, v=v, h1=h1, h2=h2,
            c1=c1, c2=c2, pref1=pref1, pref2=pref2, ac=ac, bc=bc)
end

# Horner evaluation of a degree-six polynomial and its first derivative.
@inline function _polynomial(c, eta)
    p = c[7]
    dp = zero(eta + p)
    for i in 6:-1:1
        dp = dp*eta + p
        p = p*eta + c[i]
    end
    return p, dp
end

# Appendix A.11 and A.31. C is the reciprocal compressibility term.
@inline function _compressibility(mbar, eta)
    q = 1.0 - eta
    q2 = 2.0 - eta
    f = (8.0*eta - 2.0*eta^2) / q^4
    h = eta*(20.0 + eta*(-27.0 + eta*(12.0 - 2.0*eta))) / (q*q2)^2
    C = inv(1.0 + mbar*f + (1.0 - mbar)*h)
    df = (8.0 + 20.0*eta - 4.0*eta^2) / q^5
    dh = (40.0 - 48.0*eta + 12.0*eta^2 + 2.0*eta^3) / (q*q2)^3
    dC = -C^2 * (mbar*df + (1.0 - mbar)*dh)
    return C, dC
end

# A.7 for like segments factorizes as
# g_ii = (1+r_i)(1+2*r_i)/(1-eta), r_i = h_i*eta/(1-eta).
@inline function _logcontact(r, lnq)
    return log1p(r) + log1p(2.0*r) - lnq
end

@inline function _contact_z(r, eta, q)
    return (eta + r/(1.0+r) + 2.0*r/(1.0+2.0*r)) / q
end

# Dimensionless residual molar Helmholtz energy, Ares/(RT).
function _energy(g, eta)
    q = 1.0 - eta
    t = eta/q
    lnq = log1p(-eta)
    ahs = 3.0*g.u*t + g.v*t/q + (g.v - 1.0)*lnq
    ahc = g.mbar*ahs -
          g.c1*_logcontact(g.h1*t, lnq) -
          g.c2*_logcontact(g.h2*t, lnq)
    I1, dI1 = _polynomial(g.ac, eta)
    I2, dI2 = _polynomial(g.bc, eta)
    C, dC = _compressibility(g.mbar, eta)
    adisp = -eta*(g.pref1*I1 + g.pref2*C*I2)
    return ahc + adisp
end

# Analytical eta*d(ares)/deta, equations A.24 through A.31.
function _zres(g, eta)
    q = 1.0 - eta
    t = eta/q
    zhs = t + 3.0*g.u*eta/q^2 + g.v*eta^2*(3.0 - eta)/q^3
    zhc = g.mbar*zhs -
          g.c1*_contact_z(g.h1*t, eta, q) -
          g.c2*_contact_z(g.h2*t, eta, q)

    I1, dI1 = _polynomial(g.ac, eta)
    I2, dI2 = _polynomial(g.bc, eta)
    C, dC = _compressibility(g.mbar, eta)
    zdisp = -eta * (g.pref1*(I1 + eta*dI1) +
                    g.pref2*(C*(I2 + eta*dI2) + eta*dC*I2))
    return zhc + zdisp
end

@inline _reduced_pressure(g, eta) = eta * (1.0 + _zres(g, eta))

# Complex-step differentiation avoids subtracting nearly equal energies.
# Every perturbation is made with the external molar density fixed.
function _temperature_derivative(T, x, par, rho)
    tc = complex(T, CS_STEP)
    gc = _mixture(tc, x, par)
    return imag(_energy(gc, rho*gc.b)) / CS_STEP
end

# Direction (1,-1) on the binary composition simplex. This directly
# evaluates the difference of the two unconstrained derivatives in A.33.
function _composition_derivatives(T, x, par, rho)
    xc = (complex(x[1], CS_STEP), complex(x[2], -CS_STEP))
    gc = _mixture(T, xc, par)
    ec = rho*gc.b
    ax = imag(_energy(gc, ec)) / CS_STEP
    zx = imag(_zres(gc, ec)) / CS_STEP
    return ax, zx
end

@inline function _slope(g, eta)
    # d(P/RT)/d(rho) = d(eta*Z)/d(eta).
    return imag(_reduced_pressure(g, complex(eta, CS_STEP))) / CS_STEP
end