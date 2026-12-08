# Gross and Sadowski (2001), Table 1, with the additional digits and
# second-integral multipliers from the supplied PERTPAR routine.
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
    ( 0.72409469413165,  -0.57554980753450,  0.09768831158356),
    ( 1.11913959304690*2, 0.34975477607218*2, -0.12787874908050*2),
    (-1.33419498282114*3, 1.29752244631769*3, -3.05195205099107*3),
    (-5.25089420371162*4, -4.30386791194303*4, 5.16051899359931*4),
    ( 5.37112827253230*5, 38.5344528930499*5, -7.76088601041257*5),
    (34.4252230677698*6, -26.9710769414608*6, 15.6044623461691*6),
    (-50.8003365888685*7, -23.6010990650801*7, -4.23812936930675*7)
)

struct Fluid
    n::Int
    m::NTuple{2,Float64}
    sigma::NTuple{2,Float64}
    energy::NTuple{2,Float64}
    k::Float64
end

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(values, n, label)
    (values isa AbstractVector || values isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(values) == n ||
        throw(ArgumentError("$label must have $n entries"))
    return nothing
end

function _pair(values, n, label)
    _vector(values, n, label)
    first = _positive(values[1], label)
    second = n == 1 ? first : _positive(values[2], label)
    return (first, second)
end

function _inputs(T, x, m, sigma, energy, kij)
    temp = _positive(T, "temperature")
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components required"))

    for xi in x
        xi isa Real && isfinite(xi) && 0 <= xi <= 1 ||
            throw(ArgumentError("mole fractions must be finite and in [0,1]"))
    end
    total = sum(Float64(xi) for xi in x)
    abs(total-1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition = n == 1 ? (1.0, 0.0) :
        (Float64(x[1])/total, Float64(x[2])/total)

    segments = _pair(m, n, "m")
    diameters = _pair(sigma, n, "sigma_A")
    energies = _pair(energy, n, "epsilon_K")

    kij isa AbstractMatrix && size(kij) == (n,n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    for i in 1:n, j in 1:n
        kij[i,j] isa Real && isfinite(kij[i,j]) ||
            throw(ArgumentError("kij must contain finite real values"))
        if i == j
            abs(kij[i,j]) <= 1.0e-14 ||
                throw(ArgumentError("kij must have zero diagonal"))
        else
            isapprox(kij[i,j], kij[j,i]; atol=1.0e-14, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    k = n == 1 ? 0.0 : (Float64(kij[1,2])+Float64(kij[2,1]))/2.0
    return temp, composition, Fluid(n, segments, diameters, energies, k)
end

@inline function _coefficients(table, mean_m)
    f = 1.0 - 1.0/mean_m
    g = f*(1.0 - 2.0/mean_m)
    ntuple(i -> table[i][1] + f*table[i][2] + g*table[i][3], 7)
end

@inline function _poly(a, eta)
    value = a[7]
    for i in 6:-1:1
        value = value*eta + a[i]
    end
    return value
end

# Both pure and binary systems share this calculation. A pure component
# has a duplicate, zero-weight second entry internally.
function _mixture(f::Fluid, T, x)
    m1, m2 = f.m
    s1, s2 = f.sigma
    e1, e2 = f.energy
    x1, x2 = x

    d1 = s1*(1.0 - 0.12*exp(-3.0*e1/T))
    d2 = s2*(1.0 - 0.12*exp(-3.0*e2/T))
    w1 = x1*m1
    w2 = x2*m2

    M0 = w1+w2
    M1 = w1*d1 + w2*d2
    M2 = w1*_sq(d1) + w2*_sq(d2)
    M3 = w1*_cube(d1) + w2*_cube(d2)

    # Lorentz-Berthelot combining rules, including the unlike energy
    # correction before evaluating either dispersion order.
    s12 = 0.5*(s1+s2)
    u11 = e1/T
    u22 = e2/T
    u12 = (1.0-f.k)*sqrt(e1*e2)/T

    v11 = _sq(w1)*_cube(s1)
    v22 = _sq(w2)*_cube(s2)
    v12 = 2.0*w1*w2*_cube(s12)
    order1 = v11*u11 + v12*u12 + v22*u22
    order2 = v11*_sq(u11) + v12*_sq(u12) + v22*_sq(u22)

    return (
        M=M0,
        M3=M3,
        B=3.0*M1*M2/M3,
        C=_cube(M2)/_sq(M3),
        q1=0.5*d1*M2/M3,
        q2=0.5*d2*M2/M3,
        chain1=x1*(1.0-m1),
        chain2=x2*(1.0-m2),
        order1=order1,
        order2=order2,
        a=_coefficients(AP, M0),
        b=_coefficients(BP, M0)
    )
end

@inline function _contact_log(q, h, logw)
    # g_ii = (1 + q*h)*(1 + 2*q*h)/(1-eta)
    log1p(q*h) + log1p(2.0*q*h) - logw
end

# Dimensionless residual Helmholtz energy Ares/(nRT).
# The moment ratios remove divisions by density at the ideal-gas limit.
function _alpha(mix, eta)
    w = 1.0-eta
    iw = inv(w)
    h = eta*iw
    logw = log1p(-eta)

    # Equations A.4 through A.9, with the segment count included in hs.
    hs = mix.B*h + mix.C*h*iw + (mix.C-mix.M)*logw
    chain = mix.chain1*_contact_log(mix.q1, h, logw) +
            mix.chain2*_contact_log(mix.q2, h, logw)

    I1 = _poly(mix.a, eta)
    I2 = _poly(mix.b, eta)

    # Corrected reciprocal in A.11, consistent with equations 13 and 25.
    f1 = eta*(8.0-2.0*eta)*_sq(_sq(iw))
    f2 = eta*(20.0 + eta*(-27.0 + eta*(12.0-2.0*eta))) /
         _sq(w*(2.0-eta))
    C1 = inv(1.0 + mix.M*f1 + (1.0-mix.M)*f2)

    # 6 eta/M3 equals pi times molecular number density in inverse A^3.
    dispersion = -6.0*(eta/mix.M3)*
        (2.0*I1*mix.order1 + mix.M*C1*I2*mix.order2)

    return hs + chain + dispersion
end

@inline function _check_eta(eta)
    isfinite(eta) && 0.0 < eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction outside (0, pi/(3 sqrt(2))]"))
    return eta
end

# At fixed T and composition, r is a linear relative density increment.
# Hence Z = 1 + a_r and (dP/drho)/(RT) = 1 + 2a_r + a_rr.
@inline function _mechanics(mix, eta::Float64)
    a = _alpha(mix, Jet(eta, eta, 0.0))
    return (a=a.v, Z=1.0+a.r, D=1.0+2.0*a.r+a.rr)
end

# Composition is differentiated along (x1+c,x2-c) at constant density.
# This directly gives the difference of the two unconstrained derivatives
# appearing in A.33 and retains the explicit derivative of the chain weights.
function _point(f::Fluid, T, x, rho)
    xc = (Jet(x[1], 0.0, 1.0), Jet(x[2], 0.0, -1.0))
    mix = _mixture(f, T, xc)
    s = PACK*rho
    eta = Jet(s, s, 0.0)*mix.M3
    _check_eta(eta.v)
    a = _alpha(mix, eta)
    return (
        a=a.v, Z=1.0+a.r, D=1.0+2.0*a.r+a.rr,
        ax=a.c, E=a.rc, axx=a.cc, eta=eta.v
    )
end

# The c direction now gives T*(da/dT) at fixed molar density and x.
function _temperature_derivative(f::Fluid, T, x, rho)
    mix = _mixture(f, Jet(T, 0.0, T), x)
    a = _alpha(mix, (PACK*rho)*mix.M3)
    return a.c
end