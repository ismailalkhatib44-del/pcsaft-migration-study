# All number densities exposed to this kernel are mol/m^3.
# PC-SAFT's internal density is molecules/angstrom^3.
# The model is generic in the temperature and unconstrained composition
# so complex-step differentiation can be performed at fixed molar density.

function _model(T,x,p)
    n = length(x)
    d = [p.s[i]*(1-0.12*exp(-3*p.e[i]/T)) for i in 1:n]
    m = zero(x[1])
    s1 = zero(T+x[1])
    s2 = zero(s1)
    s3 = zero(s1)
    E1 = zero(s1)
    E2 = zero(s1)
    for i in 1:n
        xm = x[i]*p.m[i]
        m += xm
        s1 += xm*d[i]
        s2 += xm*d[i]^2
        s3 += xm*d[i]^3
        for j in 1:n
            sig = (p.s[i]+p.s[j])/2
            epsT = sqrt(p.e[i]*p.e[j])*(1-p.k[i,j]-T*p.dk[i,j])/T
            weight = xm*x[j]*p.m[j]*sig^3
            E1 += weight*epsT
            E2 += weight*epsT^2
        end
    end
    u = (m-1)/m
    v = u*(m-2)/m
    a = ntuple(i -> AC[i][1]+u*AC[i][2]+v*AC[i][3],7)
    b = ntuple(i -> BC[i][1]+u*BC[i][2]+v*BC[i][3],7)
    # Express the moments and contact values in terms of eta. These
    # ratios remain finite in the zero-density limit.
    B1 = 3*s1*s2/(m*s3)
    B2 = s2^3/(m*s3^2)
    contact = [0.5*d[i]*s2/s3 for i in 1:n]
    chain = [x[i]*(p.m[i]-1) for i in 1:n]
    fac = (pi/6)*NA*ANGSTROM3*s3
    return (T=T,m=m,a=a,b=b,B1=B1,B2=B2,contact=contact,chain=chain,
            D1=12*E1/s3,D2=6*m*E2/s3,fac=fac,rt=p.rp*T)
end

@inline function _poly(a,h)
    # Polynomial and derivative of h times polynomial, A.16 and A.29.
    val = a[7]+zero(h)
    der = 7*a[7]+zero(h)
    for i in 6:-1:1
        val = val*h+a[i]
        der = der*h+i*a[i]
    end
    return val,der
end

@inline function _c12(m,h)
    w = 1-h
    t = 2-h
    C1 = inv(1+m*(8*h-2*h^2)/w^4+
             (1-m)*(20*h-27*h^2+12*h^3-2*h^4)/(w*t)^2)
    C2 = -C1^2*(m*(-4*h^2+20*h+8)/w^5+
                (1-m)*(2*h^3+12*h^2-48*h+40)/(w*t)^3)
    return C1,C2
end

@inline function _z(c,h)
    w = 1-h
    zhs = h/w+c.B1*h/w^2+c.B2*h^2*(3-h)/w^3
    zhc = c.m*zhs
    for i in eachindex(c.chain)
        u = c.contact[i]*h/w
        # g_ii = (1+u)(1+2u)/(1-eta), with u proportional to eta/(1-eta).
        zhc -= c.chain[i]*(h+u/(1+u)+2*u/(1+2*u))/w
    end
    _,dI1 = _poly(c.a,h)
    I2,dI2 = _poly(c.b,h)
    C1,C2 = _c12(c.m,h)
    zd = -h*(c.D1*dI1+c.D2*(C1*dI2+C2*h*I2))
    return 1+zhc+zd
end

@inline function _a(c,h)
    w = 1-h
    lw = log1p(-h)
    ahs = c.B1*h/w+c.B2*h/w^2+(c.B2-1)*lw
    ahc = c.m*ahs
    for i in eachindex(c.chain)
        u = c.contact[i]*h/w
        ahc -= c.chain[i]*(log1p(u)+log1p(2*u)-lw)
    end
    I1,_ = _poly(c.a,h)
    I2,_ = _poly(c.b,h)
    C1,_ = _c12(c.m,h)
    return ahc-h*(c.D1*I1+c.D2*C1*I2)
end

@inline _reducedP(c,h) = h*_z(c,h)
@inline _pressure(c,h) = _reducedP(c,h)*c.rt/c.fac

@inline function _slope(c,h)
    # d(eta Z)/d eta = (dP/d rho_mol)_T / (R T)
    return imag(_reducedP(c,complex(h,CSSTEP)))/CSSTEP
end

function _checketa(h)
    isfinite(h) && 0 < h <= MAXETA ||
        throw(DomainError(h,"packing fraction outside (0, pi/(3 sqrt(2))]"))
    return h
end

function _mu(T,n,x,p,c,h,z,a)
    if length(x) == 1
        return [a+z-1]
    end
    # A.33 uses independent x derivatives at fixed T and molecular density.
    # Differentiating A.4 directly retains the explicit chain log term.
    grad = zeros(length(x))
    xc = ComplexF64.(x)
    for k in eachindex(x)
        xc[k] = complex(x[k],CSSTEP)
        ck = _model(T,xc,p)
        grad[k] = imag(_a(ck,n*ck.fac))/CSSTEP
        xc[k] = complex(x[k],0.0)
    end
    offset = a+(z-1)-sum(x .* grad)
    return grad .+ offset
end

function _point(T,n,x,p,c=_model(T,x,p))
    h = _checketa(n*c.fac)
    z = _z(c,h)
    a = _a(c,h)
    P = n*c.rt*z
    mu = _mu(T,n,x,p,c,h,z,a)
    all(isfinite,mu) && all(isfinite,(P,z,a)) ||
        throw(ErrorException("nonfinite PC-SAFT result"))
    lp = z > 0 ? mu .- log(z) : fill(NaN,length(x))
    return (rho_mol_m3=n,rho_kg_m3=n*sum(x .* p.M),eta=h,
            Z=z,P_Pa=P,Ares_J_mol=p.ra*T*a,ared=a,
            muskT_k=mu,lnphi=lp)
end

function _caloric(T,n,x,p,state)
    # A.46 and A.48. Keep n fixed, including in the perturbed value of eta.
    dt = CSSTEP*T
    ct = _model(complex(T,dt),x,p)
    at = imag(_a(ct,n*ct.fac))/dt
    u = -T*at
    H = p.ra*T*(u+state.Z-1)
    Sv = p.ra*(u-state.ared)
    Sp = Sv+p.ra*log(state.Z)
    G = p.ra*T*(state.ared+state.Z-1-log(state.Z))
    all(isfinite,(H,Sv,Sp,G)) || throw(ErrorException("invalid caloric result"))
    return (Hres_J_mol=H,Sres_J_mol_K=Sv,Sres_Trho_J_mol_K=Sv,
            Sres_TP_J_mol_K=Sp,Gres_J_mol=G,Ures_J_mol=p.ra*T*u)
end

function evaluate_pressure(T_K,rho_mol_m3,x,m,sigma_A,epsilon_K,kij)
    T = _positive(T_K,"T_K")
    n = _positive(rho_mol_m3,"rho_mol_m3")
    p = _params(m,sigma_A,epsilon_K,nothing,kij)
    xx = _composition(x,length(p.m))
    c = _model(T,xx,p)
    h = _checketa(n*c.fac)
    z = _z(c,h)
    P = n*R*T*z
    A = R*T*_a(c,h)
    all(isfinite,(P,z,A)) || throw(ErrorException("nonfinite fixed-density result"))
    return (converged=true,P_Pa=P,Z=z,Ares_J_mol=A,eta=h,
            rho_mol_m3=n,mechanically_stable=_slope(c,h)>0)
end