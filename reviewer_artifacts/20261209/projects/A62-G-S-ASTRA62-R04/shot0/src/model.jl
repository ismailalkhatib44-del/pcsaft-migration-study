# Gross and Sadowski (2001), Appendix A.
# Coefficients retain the precision of PERTPAR in the supplied source.
# The second integral's coefficients include the original row multipliers.

const AP = (
    (  0.91056314451539, -0.30840169182720, -0.09061483509767),
    (  0.63612814494991,  0.18605311591713,  0.45278428063920),
    (  2.68613478913903, -2.50300472586548,  0.59627007280101),
    (-26.5473624914884,  21.4197936296668,  -1.72418291311787),
    ( 97.7592087835073, -65.2558853303492,  -4.13021125311661),
    (-159.591540865600,  83.3186804808856,  13.7766318697211),
    ( 91.2977740839123, -33.7469229297323,  -8.67284703679646)
)

const BP = (
    ( 0.72409469413165,    -0.57554980753450,    0.09768831158356),
    ( 2.0*1.11913959304690, 2.0*0.34975477607218, -2.0*0.12787874908050),
    (-3.0*1.33419498282114, 3.0*1.29752244631769, -3.0*3.05195205099107),
    (-4.0*5.25089420371162, -4.0*4.30386791194303, 4.0*5.16051899359931),
    ( 5.0*5.37112827253230, 5.0*38.5344528930499, -5.0*7.76088601041257),
    ( 6.0*34.4252230677698, -6.0*26.9710769414608, 6.0*15.6044623461691),
    (-7.0*50.8003365888685, -7.0*23.6010990650801, -7.0*4.23812936930675)
)

# Pure fluids occupy the first slot with zero weight in the second.
# Duplicating their parameters permits a common expression for both cases.
struct Fluid
    n::Int
    m::NTuple{2,Float64}
    sigma::NTuple{2,Float64}
    epsilon::NTuple{2,Float64}
    k12::Float64
end

function _finite(v, label)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    f = Float64(v)
    isfinite(f) || throw(ArgumentError("$label must be finite"))
    return f
end

function _positive(v, label)
    f = _finite(v, label)
    f > 0.0 || throw(ArgumentError("$label must be positive"))
    return f
end

function _vector_length(a, label)
    (a isa AbstractVector || a isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    return length(a)
end

function _positive_pair(a, n, label)
    _vector_length(a, label) == n ||
        throw(DimensionMismatch("$label must have $n entries"))
    a1 = _positive(a[1], "$label[1]")
    a2 = n == 2 ? _positive(a[2], "$label[2]") : a1
    return (a1, a2)
end

function _fluid(m, sigma_A, epsilon_K, kij)
    n = _vector_length(m, "m")
    n in (1, 2) ||
        throw(DimensionMismatch("one or two components are required"))
    ms = _positive_pair(m, n, "m")
    sig = _positive_pair(sigma_A, n, "sigma_A")
    epsk = _positive_pair(epsilon_K, n, "epsilon_K")

    (kij isa AbstractMatrix && size(kij) == (n,n)) ||
        throw(DimensionMismatch("kij must be a $n by $n matrix"))

    for i in 1:n
        abs(_finite(kij[i,i], "kij diagonal")) <= 1.0e-14 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end

    k = 0.0
    if n == 2
        a = _finite(kij[1,2], "kij[1,2]")
        b = _finite(kij[2,1], "kij[2,1]")
        isapprox(a, b; rtol=1.0e-12, atol=1.0e-14) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5*a + 0.5*b
    end
    return Fluid(n, ms, sig, epsk, k)
end

function _composition(x, n)
    _vector_length(x, "composition") == n ||
        throw(DimensionMismatch("composition must have $n entries"))
    a = _finite(x[1], "x[1]")
    b = n == 2 ? _finite(x[2], "x[2]") : 0.0
    (a >= 0.0 && b >= 0.0) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = a+b
    abs(total-1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return (a/total, b/total)
end

@inline function _coefficient(row, u, v)
    row[1] + u*row[2] + v*row[3]
end

@inline function _poly(c, e)
    p = c[7]
    for i in 6:-1:1
        p = c[i] + e*p
    end
    return p
end

# The moments are M_j = sum_i x_i m_i d_i^j, in angstrom^j.
# vol converts molar density in mol/m^3 to packing fraction.
# This function also accepts differentiated temperatures or compositions.
function _prepare(f::Fluid, T, x1, x2)
    m1, m2 = f.m
    s1, s2 = f.sigma
    e1, e2 = f.epsilon

    d1 = s1*(1.0 - 0.12*exp((-3.0*e1)/T))
    d2 = s2*(1.0 - 0.12*exp((-3.0*e2)/T))

    w1 = x1*m1
    w2 = x2*m2
    M0 = w1+w2
    M1 = w1*d1 + w2*d2
    M2 = w1*d1*d1 + w2*d2*d2
    M3 = w1*d1*d1*d1 + w2*d2*d2*d2
    vol = PACKING_FACTOR*M3

    # Algebraically reduced hard-sphere moments, regular at zero density.
    h1 = 3.0*M1*M2/M3
    h2 = M2*M2*M2/(M3*M3)
    q1 = 0.5*d1*M2/M3
    q2 = 0.5*d2*M2/M3
    chain1 = x1*(1.0-m1)
    chain2 = x2*(1.0-m2)

    u = 1.0 - 1.0/M0
    v = u*(1.0 - 2.0/M0)
    a = ntuple(i -> _coefficient(AP[i], u, v), 7)
    b = ntuple(i -> _coefficient(BP[i], u, v), 7)

    # Lorentz-Berthelot combining rules and the two one-fluid sums.
    s12 = 0.5*(s1+s2)
    t11 = e1/T
    t22 = e2/T
    t12 = ((1.0-f.k12)*sqrt(e1)*sqrt(e2))/T
    w11 = w1*w1*(s1*s1*s1)
    w22 = w2*w2*(s2*s2*s2)
    w12 = 2.0*w1*w2*(s12*s12*s12)
    order1 = w11*t11 + w12*t12 + w22*t22
    order2 = w11*t11*t11 + w12*t12*t12 + w22*t22*t22

    # Incorporate rho_number = 6 eta/(pi M3) in the prefactors.
    D1 = 12.0*order1/M3
    D2 = 6.0*M0*order2/M3

    return (vol=vol, mbar=M0, h1=h1, h2=h2,
            q1=q1, q2=q2, chain1=chain1, chain2=chain2,
            a=a, b=b, D1=D1, D2=D2)
end

@inline function _contact_log(q, e, logu)
    # g_ii = (1+(q-1)eta)(1+(2q-1)eta)/(1-eta)^3
    log1p((q-1.0)*e) + log1p((2.0*q-1.0)*e) - 3.0*logu
end

# Dimensionless molar residual Helmholtz energy Ares/(RT).
# All thermodynamic derivatives are taken from this single expression.
@inline function _energy(c, e)
    u = 1.0-e
    iu = inv(u)
    iu2 = iu*iu
    logu = log1p(-e)

    ahs = c.h1*e*iu + c.h2*e*iu2 + (c.h2-c.mbar)*logu
    achain = c.chain1*_contact_log(c.q1,e,logu) +
             c.chain2*_contact_log(c.q2,e,logu)

    # The reciprocal in C1 corrects the printed form of equation A.11,
    # as specified by Gross in PC_SAFT_PROP.f.
    f1 = e*(8.0-2.0*e)*iu2*iu2
    w = iu/(2.0-e)
    f2 = e*(20.0+e*(-27.0+e*(12.0-2.0*e)))*w*w
    C1 = inv(1.0+c.mbar*f1+(1.0-c.mbar)*f2)
    I1 = _poly(c.a,e)
    I2 = _poly(c.b,e)
    adisp = -e*(c.D1*I1 + c.D2*C1*I2)

    return ahs + achain + adisp
end

@inline function _ordinary(f, T, x)
    c = _prepare(f, T, x[1], x[2])
    (isfinite(c.vol) && c.vol > 0.0) ||
        throw(DomainError(c.vol, "invalid effective segment volume"))
    return c
end

@inline function _composition_model(f, T, x)
    _prepare(f, T, _secondary(x[1],1.0), _secondary(x[2],-1.0))
end

@inline function _derivatives(cx, rho::Float64)
    # Both density and the composition-dependent packing volume vary.
    _energy(cx, _radial(rho)*cx.vol)
end

@inline function _temperature_derivative(f, T, x, rho)
    ct = _prepare(f, _secondary(T,T), x[1], x[2])
    return _energy(ct, rho*ct.vol).s
end

@inline _slope(a::Jet) = 1.0 + 2.0*a.r + a.rr