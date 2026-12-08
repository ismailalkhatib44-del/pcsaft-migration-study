# Gross and Sadowski (2001), Table 1.
# Row j+1 is coefficient family j, column i+1 is the power eta^i.
const A_COEFF = [
    0.9105631445  0.6361281449  2.6861347891 -26.547362491  97.759208784 -159.59154087  91.297774084
   -0.3084016918  0.1860531159 -2.5030047259  21.419793629 -65.255885330   83.318680481 -33.746922930
   -0.0906148351  0.4527842806  0.5962700728  -1.7241829131 -4.1302112531 13.776631870  -8.6728470368
]

const B_COEFF = [
    0.7240946941  2.2382791861 -4.0025849485 -21.003576815  26.855641363  206.55133841 -355.60235612
   -0.5755498075  0.6995095521  3.8925673390 -17.215471648 192.67226447  -161.82646165 -165.20769346
    0.0976883116 -0.2557574982 -9.1558561530  20.642075974 -38.804430052   93.626774077 -29.666905585
]

univ_cst(q::NamedTuple) = (converged=true, a=copy(A_COEFF), b=copy(B_COEFF))

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    z = Float64(v)
    isfinite(z) && z > 0 || throw(ArgumentError("$label must be finite and positive"))
    return z
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real, v) || throw(ArgumentError("$label must contain real numbers"))
    a = Float64[t for t in v]
    all(isfinite, a) || throw(ArgumentError("$label contains a nonfinite value"))
    return a
end

function _composition(v, n; normalized=true)
    x = _vector(v, "x")
    length(x) == n && n > 0 || throw(ArgumentError("invalid composition dimension"))
    all(t -> t >= 0, x) || throw(ArgumentError("negative mole fraction"))
    s = sum(x)
    isfinite(s) && s > 0 || throw(ArgumentError("empty composition"))
    if normalized
        abs(s-1) <= 1e-10 || throw(ArgumentError("mole fractions must sum to one"))
        x ./= s
    end
    return x
end

function _matrix(k, n, label)
    k isa AbstractMatrix || throw(ArgumentError("$label must be a matrix"))
    size(k) == (n,n) || throw(ArgumentError("incorrect dimensions for $label"))
    all(t -> t isa Real, k) || throw(ArgumentError("$label must be real"))
    a = Matrix{Float64}(k)
    all(isfinite, a) || throw(ArgumentError("nonfinite $label"))
    for i in 1:n
        a[i,i] == 0 || throw(ArgumentError("$label must have a zero diagonal"))
        for j in 1:i-1
            a[i,j] == a[j,i] || throw(ArgumentError("$label must be symmetric"))
        end
    end
    return a
end

function _parameters(m, sigma, epsilon_K, masses, kij, units; slope=nothing)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    n = length(mm)
    n > 0 && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter dimensions disagree"))
    all(>(0), mm) && all(>(0), ss) && all(>(0), ee) ||
        throw(ArgumentError("m, sigma_A and epsilon_K must be positive"))
    if masses === nothing
        ww = zeros(n)
    else
        ww = _vector(masses, "molar_mass_g_mol")
        length(ww) == n && all(>(0), ww) ||
            throw(ArgumentError("a positive molar mass is required for each component"))
        ww ./= 1000.0
    end
    kk = _matrix(kij,n,"kij")
    sk = slope === nothing ? zeros(n,n) : _matrix(slope,n,"interaction slope")
    return (m=mm, sigma=ss, epsK=ee, mass=ww, k0=kk, kt=sk, units=units)
end

function _phase(s; stable=true)
    s isa AbstractString || throw(ArgumentError("phase must be a string"))
    s == "liquid" && return :liquid
    s == "vapor" && return :vapor
    stable && s == "stable" && return :stable
    throw(ArgumentError(stable ? "phase must be liquid, vapor or stable" :
                                 "phase must be liquid or vapor"))
end

_mass(p,x) = sum(x[i]*p.mass[i] for i in eachindex(x))

function _coefficients(C, mb)
    r = (mb-1)/mb
    s = r*(mb-2)/mb
    return ntuple(j -> C[1,j] + r*C[2,j] + s*C[3,j], 7)
end

# All expressions below are analytic in the differentiated variable.
# Complex-step differentiation therefore evaluates the unconstrained
# composition derivatives and the fixed-volume temperature derivative
# without subtracting nearly equal Helmholtz energies.
function _prepare(T, x, p)
    n = length(x)
    d = [p.sigma[i]*(1-0.12*exp(-3*p.epsK[i]/T)) for i in 1:n]
    mb = sum(x[i]*p.m[i] for i in 1:n)
    s1 = sum(x[i]*p.m[i]*d[i] for i in 1:n)
    s2 = sum(x[i]*p.m[i]*d[i]^2 for i in 1:n)
    s3 = sum(x[i]*p.m[i]*d[i]^3 for i in 1:n)
    shape1 = s1*s2/(mb*s3)
    shape2 = s2^3/(mb*s3^2)
    w = [d[i]*s2/(2*s3) for i in 1:n]
    chain = [x[i]*(p.m[i]-1) for i in 1:n]
    v1 = zero(mb+T)
    v2 = zero(mb+T)
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i]+p.sigma[j])/2
        kij = p.k0[i,j] + T*p.kt[i,j]
        eij = sqrt(p.epsK[i]*p.epsK[j])*(1-kij)/T
        weight = x[i]*x[j]*p.m[i]*p.m[j]*sigmaij^3
        v1 += weight*eij
        v2 += weight*eij^2
    end
    scale = (pi/6)*p.units.NA*1e-30*s3
    return (T=T, x=x, p=p, mb=mb, shape1=shape1, shape2=shape2,
            w=w, chain=chain, v1=v1, v2=v2, scale=scale,
            pscale=p.units.Rp*T/scale, dispersion=6/s3,
            a=_coefficients(A_COEFF,mb), b=_coefficients(B_COEFF,mb))
end

# Horner evaluation of I and the derivative of eta*I.
@inline function _integral(a, e)
    v = a[7] + zero(e)
    dv = zero(v)
    for j in 6:-1:1
        dv = dv*e + v
        v = v*e + a[j]
    end
    return v, v+e*dv
end

@inline function _compression(mb,e)
    u = 1-e
    v = 2-e
    D = 1 + mb*(8*e-2*e^2)/u^4 +
        (1-mb)*(20*e-27*e^2+12*e^3-2*e^4)/(u*v)^2
    C1 = inv(D)
    C2 = -C1^2*(mb*(-4*e^2+20*e+8)/u^5 +
                  (1-mb)*(2*e^3+12*e^2-48*e+40)/(u*v)^3)
    return C1,C2
end

# A.24-A.31. The moment ratios remove divisions by density at dilution.
@inline function _z(c,e)
    u = 1-e
    r = e/u
    zhs = r + 3*c.shape1*e/u^2 + c.shape2*(3-e)*e^2/u^3
    zhc = c.mb*zhs
    for i in eachindex(c.w)
        w = c.w[i]*r
        dlogg = r + w/u*(inv(1+w)+2/(1+2*w))
        zhc -= c.chain[i]*dlogg
    end
    _,D1 = _integral(c.a,e)
    I2,D2 = _integral(c.b,e)
    C1,C2 = _compression(c.mb,e)
    zd = -c.dispersion*e*(2*D1*c.v1 + c.mb*(C1*D2+C2*e*I2)*c.v2)
    return 1+zhc+zd
end

@inline _pressure(c,e) = c.pscale*e*_z(c,e)

_logone(x::Real) = log1p(x)
_logone(x::Complex) = log(1+x)

# Reduced residual molar Helmholtz free energy, A.3-A.19.
function _ares(c,e)
    u = 1-e
    lu = _logone(-e)
    ahs = 3*c.shape1*e/u + c.shape2*e/u^2 + (c.shape2-1)*lu
    ahc = c.mb*ahs
    for i in eachindex(c.w)
        w = c.w[i]*e/u
        # g_ii = (1+w)(1+2w)/(1-eta), from Appendix A.7.
        ahc -= c.chain[i]*(_logone(w)+_logone(2*w)-lu)
    end
    I1,_ = _integral(c.a,e)
    I2,_ = _integral(c.b,e)
    C1,_ = _compression(c.mb,e)
    return ahc - c.dispersion*e*(2*I1*c.v1+c.mb*C1*I2*c.v2)
end

function _valid_eta(e)
    isfinite(e) && 0 < e <= ETA_MAX ||
        throw(DomainError(e,"packing fraction must be positive and at most pi/(3 sqrt(2))"))
end

function _chemical(c,e,z,a)
    rho = e/c.scale
    n = length(c.x)
    if n == 1 && c.x[1] == 1
        return [a+z-1]
    end
    ax = Vector{Float64}(undef,n)
    xc = ComplexF64.(c.x)
    for k in 1:n
        xc[k] = complex(c.x[k],CS_STEP)
        ck = _prepare(c.T,xc,c.p)
        ax[k] = imag(_ares(ck,rho*ck.scale))/CS_STEP
        xc[k] = complex(c.x[k],0.0)
    end
    # Includes the explicit -(m_k-1)ln(g_kk) from differentiating A.4.
    common = a+(z-1)-sum(c.x[i]*ax[i] for i in 1:n)
    return ax .+ common
end

function _temperature_term(c,e)
    rho = e/c.scale
    ct = _prepare(complex(c.T,CS_STEP),c.x,c.p)
    return c.T*imag(_ares(ct,rho*ct.scale))/CS_STEP
end

function _basic(c,e)
    _valid_eta(e)
    Z = _z(c,e)
    a = _ares(c,e)
    rho = e/c.scale
    P = c.pscale*e*Z
    A = c.p.units.R*c.T*a
    all(isfinite,(P,Z,A,rho)) || throw(ErrorException("nonfinite homogeneous state"))
    return (rho_mol_m3=rho, P_Pa=P, Z=Z, Ares_J_mol=A, a=a, eta=e)
end

function _state(c,e)
    b = _basic(c,e)
    b.Z > 0 || throw(DomainError(b.Z,"log fugacity requires positive Z"))
    mu = _chemical(c,e,b.Z,b.a)
    lnphi = mu .- log(b.Z)
    ta = _temperature_term(c,e)
    h = b.Z-1-ta
    # The public entropy convention compares with an ideal gas at the
    # same T and molar density. Also expose the isobaric departure (A.48).
    sv = -b.a-ta
    sp = sv+log(b.Z)
    rr = c.p.units.R
    H = rr*c.T*h
    S = rr*sv
    all(isfinite,mu) && all(isfinite,lnphi) && all(isfinite,(H,S,sp)) ||
        throw(ErrorException("nonfinite thermodynamic derivative"))
    return (converged=true, rho_mol_m3=b.rho_mol_m3,
            rho_kg_m3=b.rho_mol_m3*_mass(c.p,c.x),
            P_Pa=b.P_Pa, Z=b.Z, eta=e, Ares_J_mol=b.Ares_J_mol,
            Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_PT_J_mol_K=rr*sp,
            Gres_J_mol=rr*c.T*(b.a+b.Z-1-log(b.Z)),
            Hres_over_RT=h, muskT_k=mu, lnphi=lnphi)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Direct nonassociating PC-SAFT pressure, including the mechanically
unstable region when its packing fraction remains admissible.
"""
function evaluate_pressure(T_K,rho_mol_m3,x,m,sigma_A,epsilon_K,kij)
    T = _positive(T_K,"T_K")
    rho = _positive(rho_mol_m3,"rho_mol_m3")
    p = _parameters(m,sigma_A,epsilon_K,nothing,kij,SI)
    xx = _composition(x,length(p.m))
    c = _prepare(T,xx,p)
    b = _basic(c,rho*c.scale)
    return (converged=true,P_Pa=b.P_Pa,Z=b.Z,Ares_J_mol=b.Ares_J_mol,
            rho_mol_m3=rho,eta=b.eta)
end