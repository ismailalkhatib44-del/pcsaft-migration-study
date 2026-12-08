# Gross and Sadowski (2001), Table 1, with the additional precision
# supplied in PERTPAR. The integer multipliers in B belong to the
# coefficients themselves.
const A_COEFF = (
    ( 0.91056314451539, -0.30840169182720, -0.09061483509767),
    ( 0.63612814494991,  0.18605311591713,  0.45278428063920),
    ( 2.68613478913903, -2.50300472586548,  0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const B_COEFF = (
    ( 0.72409469413165, -0.57554980753450,  0.09768831158356),
    ( 1.11913959304690*2,  0.34975477607218*2, -0.12787874908050*2),
    (-1.33419498282114*3,  1.29752244631769*3, -3.05195205099107*3),
    (-5.25089420371162*4, -4.30386791194303*4,  5.16051899359931*4),
    ( 5.37112827253230*5, 38.5344528930499*5, -7.76088601041257*5),
    (34.4252230677698*6, -26.9710769414608*6, 15.6044623461691*6),
    (-50.8003365888685*7, -23.6010990650801*7, -4.23812936930675*7)
)

struct Fluid
    n::Int
    m1::Float64
    m2::Float64
    s1::Float64
    s2::Float64
    e1::Float64
    e2::Float64
    s12::Float64
    e12::Float64
end

function _number(a, name)
    a isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(a)
    isfinite(v) || throw(ArgumentError("$name must be finite"))
    return v
end

function _positive(a, name)
    v = _number(a, name)
    v > 0.0 || throw(ArgumentError("$name must be positive"))
    return v
end

function _vector(a, n, name)
    (a isa AbstractVector || a isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    length(a) == n || throw(DimensionMismatch("$name must have $n entries"))
    return [_positive(v, name) for v in a]
end

function _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("composition must be a vector"))
    n = length(x)
    n in (1, 2) || throw(DimensionMismatch("one or two components are required"))
    xv = [_number(v, "mole fraction") for v in x]
    all(v -> 0.0 <= v <= 1.0, xv) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    sx = sum(xv)
    abs(sx-1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    mv = _vector(m, n, "m")
    sv = _vector(sigma_A, n, "sigma_A")
    ev = _vector(epsilon_K, n, "epsilon_K")
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n,n) || throw(DimensionMismatch("kij must be $n by $n"))
    for i in 1:n
        abs(_number(kij[i,i], "kij diagonal")) <= 1.0e-14 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end
    k = 0.0
    if n == 2
        k12 = _number(kij[1,2], "kij")
        k21 = _number(kij[2,1], "kij")
        isapprox(k12, k21; rtol=1.0e-12, atol=1.0e-14) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5*(k12+k21)
    end

    # A pure fluid is represented internally by an identical second
    # component of zero mole fraction. No absent species enters its sums.
    j = n
    f = Fluid(n, mv[1], mv[j], sv[1], sv[j], ev[1], ev[j],
              0.5*(sv[1]+sv[j]), (1.0-k)*sqrt(ev[1]*ev[j]))
    xx = n == 1 ? (1.0,0.0) : (xv[1],xv[2])
    return T, xx, f
end

@inline function _series_coefficients(table, mbar)
    u = 1.0 - 1.0/mbar
    v = u*(1.0-2.0/mbar)
    ntuple(i -> table[i][1] + u*table[i][2] + v*table[i][3], 7)
end

@inline function _poly(a, eta)
    y = a[7]
    for i in 6:-1:1
        y = y*eta + a[i]
    end
    return y
end

# All quantities independent of density are collected once for each
# temperature and composition. This function also accepts Jet arguments.
function _mix(f::Fluid, T, x)
    x1, x2 = x
    d1 = f.s1*(1.0-0.12*exp(-3.0*f.e1/T))
    d2 = f.s2*(1.0-0.12*exp(-3.0*f.e2/T))
    w1 = x1*f.m1
    w2 = x2*f.m2
    m0 = w1+w2
    m1 = w1*d1+w2*d2
    m2 = w1*_sq(d1)+w2*_sq(d2)
    m3 = w1*_cube(d1)+w2*_cube(d2)

    # eta = b*rho_mol_m3
    b = (pi/6.0*NA*ANGSTROM3)*m3
    q = m2/m3
    hs1 = 3.0*m1*q
    hs2 = m2*q*q
    chain1 = x1*(1.0-f.m1)
    chain2 = x2*(1.0-f.m2)

    # A.12-A.15, including both unlike ordered pairs.
    t11 = f.e1/T
    t22 = f.e2/T
    t12 = f.e12/T
    a11 = _sq(w1)*_cube(f.s1)
    a22 = _sq(w2)*_cube(f.s2)
    a12 = 2.0*w1*w2*_cube(f.s12)
    order1 = a11*t11 + a12*t12 + a22*t22
    order2 = a11*_sq(t11) + a12*_sq(t12) + a22*_sq(t22)

    return (b=b, mbar=m0, hs1=hs1, hs2=hs2,
            chain1=chain1, chain2=chain2,
            contact1=0.5*d1*q, contact2=0.5*d2*q,
            disp1=12.0*order1/m3, disp2=6.0*m0*order2/m3,
            a=_series_coefficients(A_COEFF,m0),
            beta=_series_coefficients(B_COEFF,m0))
end

@inline function _contact_log(u, logfree)
    # g_ii = (1+u)(1+2u)/(1-eta)
    return log1p(u)+log1p(2.0*u)-logfree
end

# Dimensionless residual molar Helmholtz energy, Ares/(RT).
# Moment ratios remove the apparent 0/0 singularities of A.6 at eta=0.
@inline function _energy(c, eta)
    free = 1.0-eta
    invfree = inv(free)
    h = eta*invfree
    logfree = log1p(-eta)

    ahs = c.hs1*h + c.hs2*h*invfree + (c.hs2-c.mbar)*logfree
    achain = c.chain1*_contact_log(c.contact1*h,logfree) +
             c.chain2*_contact_log(c.contact2*h,logfree)

    I1 = _poly(c.a,eta)
    I2 = _poly(c.beta,eta)

    # The reciprocal in A.11 follows A.22-A.31 and Gross's correction.
    term1 = eta*(8.0-2.0*eta)*_sq(_sq(invfree))
    term2 = eta*(20.0+eta*(-27.0+eta*(12.0-2.0*eta))) /
            _sq(free*(2.0-eta))
    C1 = inv(1.0+c.mbar*term1+(1.0-c.mbar)*term2)

    adisp = -eta*(c.disp1*I1+c.disp2*C1*I2)
    return ahs+achain+adisp
end

# p is reduced pressure P*b/(RT). Its eta derivative is
# Z + rho*(dZ/drho), also the dimensionless isothermal stiffness.
@inline function _mechanics(c, eta::Float64)
    a = _energy(c, _rvar(eta))
    z = 1.0+a.r
    return (p=eta*z, Z=z, slope=1.0+2.0*a.r+a.rr, a=a.v)
end

function _checked_mix(f, T, x)
    c = _mix(f,T,x)
    isfinite(c.b) && c.b > 0.0 ||
        throw(DomainError(c.b, "invalid density scale"))
    return c
end