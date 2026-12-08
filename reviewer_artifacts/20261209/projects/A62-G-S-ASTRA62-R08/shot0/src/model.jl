# Gross and Sadowski (2001), Appendix A.
# Coefficients retain the precision of Gross's PERTPAR subroutine.
# Rows correspond to powers 0 through 6 of the packing fraction.

const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

# PERTPAR stores these rows before multiplication by their one-based
# row number. The multiplication is applied once in _mix.
const BP_RAW = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (1.11913959304690, 0.34975477607218, -0.12787874908050),
    (-1.33419498282114, 1.29752244631769, -3.05195205099107),
    (-5.25089420371162, -4.30386791194303, 5.16051899359931),
    (5.37112827253230, 38.5344528930499, -7.76088601041257),
    (34.4252230677698, -26.9710769414608, 15.6044623461691),
    (-50.8003365888685, -23.6010990650801, -4.23812936930675)
)

struct Fluid
    n::Int
    m::NTuple{2,Float64}
    sigma::NTuple{2,Float64}
    epsilon::NTuple{2,Float64}
    k::Float64
end

function _number(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    a = Float64(v)
    isfinite(a) || throw(ArgumentError("$name must be finite"))
    a
end

function _positive(v, name)
    a = _number(v, name)
    a > 0.0 || throw(ArgumentError("$name must be positive"))
    a
end

function _vector(v, n, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    length(v) == n ||
        throw(DimensionMismatch("$name must have $n entries"))
    nothing
end

function _pair(v, n, name)
    _vector(v, n, name)
    a = _positive(v[1], name)
    b = n == 1 ? a : _positive(v[2], name)
    (a, b)
end

function _fluid(m, sigma, epsilon, kij)
    (m isa AbstractVector || m isa Tuple) ||
        throw(ArgumentError("m must be a vector"))
    n = length(m)
    n in (1, 2) ||
        throw(DimensionMismatch("one or two components are required"))
    mm = _pair(m, n, "m")
    ss = _pair(sigma, n, "sigma_A")
    ee = _pair(epsilon, n, "epsilon_K")
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    for i in 1:n
        _number(kij[i,i], "kij") == 0.0 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end
    k = 0.0
    if n == 2
        k = _number(kij[1,2], "kij")
        k == _number(kij[2,1], "kij") ||
            throw(ArgumentError("kij must be symmetric"))
    end
    Fluid(n, mm, ss, ee, k)
end

function _composition(x, n)
    _vector(x, n, "composition")
    a = _number(x[1], "mole fraction")
    b = n == 2 ? _number(x[2], "mole fraction") : 0.0
    (0.0 <= a <= 1.0 && 0.0 <= b <= 1.0) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    s = a + b
    abs(s - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    (a/s, b/s)
end

@inline function _coefficient(row, p, q)
    row[1] + p*row[2] + q*row[3]
end

@inline function _polynomial(c, e)
    s = c[7]
    for i in 6:-1:1
        s = c[i] + e*s
    end
    s
end

# Density-independent mixture quantities. The same expression accepts
# ordinary numbers and differentiated temperatures or compositions.
function _mix(f::Fluid, T, x)
    m1, m2 = f.m
    s1, s2 = f.sigma
    e1, e2 = f.epsilon
    x1, x2 = x

    d1 = s1*(1.0 - 0.12*exp(-3.0*e1/T))
    d2 = s2*(1.0 - 0.12*exp(-3.0*e2/T))

    a1 = x1*m1
    a2 = x2*m2
    M = a1 + a2
    D1 = a1*d1 + a2*d2
    D2 = a1*_sq(d1) + a2*_sq(d2)
    D3 = a1*_cube(d1) + a2*_cube(d2)

    # eta = b*rho, with rho expressed in mol/m^3.
    volume = (pi/6.0)*D3
    b = NUMBER_FACTOR*volume

    # Eliminate ratios of vanishing moments in the hard-sphere term.
    L = 3.0*D1*D2/D3
    Q = _cube(D2)/_sq(D3)
    q1 = 0.5*d1*D2/D3
    q2 = 0.5*d2*D2/D3

    u11 = e1/T
    u22 = e2/T
    u12 = ((1.0-f.k)*sqrt(e1*e2))/T
    v11 = _sq(a1)*_cube(s1)
    v22 = _sq(a2)*_cube(s2)
    v12 = 2.0*a1*a2*_cube(0.5*(s1+s2))
    order1 = v11*u11 + v12*u12 + v22*u22
    order2 = v11*_sq(u11) + v12*_sq(u12) + v22*_sq(u22)

    p = 1.0 - inv(M)
    q = p*(1.0 - 2.0/M)
    ca = ntuple(i -> _coefficient(AP[i], p, q), 7)
    cb = ntuple(i -> i*_coefficient(BP_RAW[i], p, q), 7)

    (b=b, M=M, L=L, Q=Q, q1=q1, q2=q2,
     w1=x1*(1.0-m1), w2=x2*(1.0-m2),
     cdisp1=2.0*pi*order1/volume,
     cdisp2=pi*M*order2/volume,
     ca=ca, cb=cb)
end

function _checked_mix(f, T, x)
    c = _mix(f, T, x)
    (isfinite(c.b) && c.b > 0.0 &&
     isfinite(c.cdisp1) && isfinite(c.cdisp2)) ||
        throw(DomainError(T, "mixture parameters exceed the numerical range"))
    c
end

# A.7 for like contacts factors into
# g_ii = (1+t_i)*(1+2*t_i)/(1-eta).
@inline function _logcontact(t, logu)
    log1p(t) + log1p(2.0*t) - logu
end

# Dimensionless residual Helmholtz energy, Ares/(N k T).
# This is the common thermodynamic potential for every public interface.
@inline function _helmholtz(c, e)
    u = 1.0 - e
    w = e/u
    logu = log1p(-e)

    hs = c.L*w + c.Q*w/u + (c.Q-c.M)*logu
    chain = c.w1*_logcontact(c.q1*w, logu) +
            c.w2*_logcontact(c.q2*w, logu)

    # A.11 corrected as documented in Gross's source.
    first = e*(8.0-2.0*e)/_sq(_sq(u))
    second = e*(20.0 + e*(-27.0 + e*(12.0-2.0*e))) /
             _sq(u*(2.0-e))
    C1 = inv(1.0 + c.M*first + (1.0-c.M)*second)

    I1 = _polynomial(c.ca, e)
    I2 = _polynomial(c.cb, e)
    disp = -e*(c.cdisp1*I1 + c.cdisp2*C1*I2)
    hs + chain + disp
end

# The density seed is eta, with zero second seed. Consequently
# a.r = rho*a_rho and a.rr = rho^2*a_rhorho.
@inline function _mechanical(c, eta)
    a = _helmholtz(c, _jet(eta, eta))
    (a=a.v, zr=a.r, Z=1.0+a.r, D=1.0+2.0*a.r+a.rr)
end

@inline function _composition_mix(f, T, x)
    _mix(f, T, (_jet(x[1], 0.0, 1.0), _jet(x[2], 0.0, -1.0)))
end

@inline function _partials(cx, rho)
    _helmholtz(cx, cx.b*_jet(rho, rho))
end

@inline _slope(a::Jet) = 1.0 + 2.0*a.r + a.rr

function _thermal(f, T, x, rho)
    ct = _mix(f, _jet(T, 0.0, T), x)
    _helmholtz(ct, ct.b*rho).x
end