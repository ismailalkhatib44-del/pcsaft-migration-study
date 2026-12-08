# Directional differentiation through second order.
# dd stores the actual second derivative, with no factorial scaling.
struct Jet
    v::Float64
    d::Float64
    dd::Float64
end

Jet(x::Real) = Jet(Float64(x), 0.0, 0.0)

@inline Base.:+(x::Jet, y::Jet) = Jet(x.v+y.v, x.d+y.d, x.dd+y.dd)
@inline Base.:+(x::Jet, y::Real) = Jet(x.v+y, x.d, x.dd)
@inline Base.:+(x::Real, y::Jet) = y+x
@inline Base.:-(x::Jet) = Jet(-x.v, -x.d, -x.dd)
@inline Base.:-(x::Jet, y::Jet) = Jet(x.v-y.v, x.d-y.d, x.dd-y.dd)
@inline Base.:-(x::Jet, y::Real) = Jet(x.v-y, x.d, x.dd)
@inline Base.:-(x::Real, y::Jet) = Jet(x-y.v, -y.d, -y.dd)

@inline function Base.:*(x::Jet, y::Jet)
    return Jet(x.v*y.v,
               x.d*y.v + x.v*y.d,
               x.dd*y.v + 2.0*x.d*y.d + x.v*y.dd)
end

@inline Base.:*(x::Jet, y::Real) = Jet(x.v*y, x.d*y, x.dd*y)
@inline Base.:*(x::Real, y::Jet) = y*x

@inline function Base.:/(x::Jet, y::Jet)
    a = x.v / y.v
    b = (x.d - a*y.d) / y.v
    return Jet(a, b, (x.dd - 2.0*b*y.d - a*y.dd) / y.v)
end

@inline Base.:/(x::Jet, y::Real) = Jet(x.v/y, x.d/y, x.dd/y)
@inline Base.:/(x::Real, y::Jet) = Jet(x)/y
@inline Base.inv(x::Jet) = 1.0/x

@inline function Base.exp(x::Jet)
    a = exp(x.v)
    return Jet(a, a*x.d, a*(x.dd+x.d*x.d))
end

@inline function Base.log1p(x::Jet)
    b = x.d / (1.0+x.v)
    return Jet(log1p(x.v), b, x.dd/(1.0+x.v)-b*b)
end

@inline _cube(x) = x*x*x

# PERTPAR coefficients, retaining the precision of the supplied code.
# Each row contains the three chain-length coefficients. The factors
# in the B rows are included exactly once, as in the Fortran routine.
const A_COEFF = (
    (   0.91056314451539,  -0.30840169182720, -0.09061483509767),
    (   0.63612814494991,   0.18605311591713,  0.45278428063920),
    (   2.68613478913903,  -2.50300472586548,  0.59627007280101),
    ( -26.5473624914884,   21.4197936296668,  -1.72418291311787),
    (  97.7592087835073,  -65.2558853303492,  -4.13021125311661),
    (-159.591540865600,    83.3186804808856,  13.7766318697211),
    (  91.2977740839123,  -33.7469229297323,  -8.67284703679646)
)

const B_COEFF = (
    ( 0.72409469413165,     -0.57554980753450,      0.09768831158356),
    ( 2.0*1.11913959304690,  2.0*0.34975477607218, -2.0*0.12787874908050),
    (-3.0*1.33419498282114,  3.0*1.29752244631769, -3.0*3.05195205099107),
    (-4.0*5.25089420371162, -4.0*4.30386791194303,  4.0*5.16051899359931),
    ( 5.0*5.37112827253230,  5.0*38.5344528930499, -5.0*7.76088601041257),
    ( 6.0*34.4252230677698, -6.0*26.9710769414608,  6.0*15.6044623461691),
    (-7.0*50.8003365888685, -7.0*23.6010990650801, -7.0*4.23812936930675)
)

@inline function _coefficients(table, mbar)
    f1 = 1.0 - 1.0/mbar
    f2 = f1 * (1.0 - 2.0/mbar)
    return ntuple(i -> table[i][1] + f1*table[i][2] + f2*table[i][3],
                  Val(7))
end

@inline function _polynomial(coeff, eta)
    v = coeff[7]
    for j in 6:-1:1
        v = v*eta + coeff[j]
    end
    return v
end

# Density-independent quantities. All lengths within this kernel are in
# angstrom. b converts mol/m^3 directly to packing fraction.
function _mixture(f::Fluid, T, x1, x2)
    m1, m2 = f.m
    s1, s2 = f.sigma
    u1, u2 = f.epsilon
    d1 = s1 * (1.0 - 0.12*exp((-3.0*u1)/T))
    d2 = s2 * (1.0 - 0.12*exp((-3.0*u2)/T))

    w1 = x1*m1
    w2 = x2*m2
    mbar = w1 + w2
    M1 = w1*d1 + w2*d2
    M2 = w1*d1*d1 + w2*d2*d2
    M3 = w1*_cube(d1) + w2*_cube(d2)
    b = (pi/6.0 * MOL_TO_ANGSTROM) * M3

    # Cancelling common density factors in A.6 removes the removable
    # singularity at the ideal-gas limit.
    hs1 = 3.0*M1*M2/M3
    hs2 = _cube(M2)/(M3*M3)
    contact1 = 0.5*d1*M2/M3
    contact2 = 0.5*d2*M2/M3
    chain1 = x1*(1.0-m1)
    chain2 = x2*(1.0-m2)

    # Lorentz-Berthelot mixing, including both cross terms.
    s12 = 0.5*(s1+s2)
    u12 = (1.0-f.kij)*sqrt(u1)*sqrt(u2)
    e11 = u1/T
    e22 = u2/T
    e12 = u12/T
    v11 = w1*w1*_cube(s1)
    v22 = w2*w2*_cube(s2)
    v12 = 2.0*w1*w2*_cube(s12)
    order1 = v11*e11 + v12*e12 + v22*e22
    order2 = v11*e11*e11 + v12*e12*e12 + v22*e22*e22

    ap = _coefficients(A_COEFF, mbar)
    bp = _coefficients(B_COEFF, mbar)
    return (b=b, mbar=mbar, hs1=hs1, hs2=hs2,
            contact1=contact1, contact2=contact2,
            chain1=chain1, chain2=chain2,
            disp1=-12.0*order1/M3, disp2=-6.0*mbar*order2/M3,
            ap=ap, bp=bp)
end

function _composition_mixture(f::Fluid, T, x)
    return _mixture(f, Jet(T), Jet(x[1], 1.0, 0.0),
                    Jet(x[2], -1.0, 0.0))
end

@inline function _log_contact(c, eta, logw)
    # g_ii = (1 + u)(1 + 2u)/(1-eta), u = c*eta/(1-eta).
    return log1p((c-1.0)*eta) + log1p((2.0*c-1.0)*eta) - 3.0*logw
end

@inline function _compressibility_correction(mbar, eta)
    w = 1.0-eta
    w2 = w*w
    h = w*(2.0-eta)
    a = eta*(8.0-2.0*eta)/(w2*w2)
    b = eta*(20.0+eta*(-27.0+eta*(12.0-2.0*eta)))/(h*h)
    # The reciprocal is required by Eqs. 13 and 25 and the source
    # correction to the expanded expression in Appendix A.11.
    return inv(1.0 + mbar*a + (1.0-mbar)*b)
end

# Dimensionless residual Helmholtz energy per molecule, Ares/(N k T).
# The same expression is differentiated for all derived properties.
@inline function _helmholtz(c, eta)
    w = 1.0-eta
    logw = log1p(-eta)
    hs = c.hs1*eta/w + c.hs2*eta/(w*w) + (c.hs2-c.mbar)*logw
    chain = c.chain1*_log_contact(c.contact1, eta, logw) +
            c.chain2*_log_contact(c.contact2, eta, logw)
    I1 = _polynomial(c.ap, eta)
    I2 = _polynomial(c.bp, eta)
    C1 = _compressibility_correction(c.mbar, eta)
    disp = eta*(c.disp1*I1 + c.disp2*C1*I2)
    return hs + chain + disp
end

@inline function _density_data(c, eta::Float64)
    a = _helmholtz(c, Jet(eta, 1.0, 0.0))
    Z = 1.0 + eta*a.d
    r2 = eta*eta*a.dd
    slope = 1.0 + 2.0*eta*a.d + r2
    return (a=a.v, Z=Z, slope=slope, r2=r2)
end

# Derivatives at fixed T in the independent coordinates rho and x1,
# with x2 = 1-x1. Polarization supplies the mixed derivative.
function _phase_data(c, cx, rho)
    eta = c.b*rho
    d = _density_data(c, eta)
    ax = _helmholtz(cx, cx.b*rho)
    combined = _helmholtz(cx, cx.b*Jet(rho, rho, 0.0))
    cross = 0.5*(combined.dd - ax.dd - d.r2)
    return (a=d.a, Z=d.Z, slope=d.slope, ax=ax.d,
            axx=ax.dd, cross=cross, eta=eta)
end