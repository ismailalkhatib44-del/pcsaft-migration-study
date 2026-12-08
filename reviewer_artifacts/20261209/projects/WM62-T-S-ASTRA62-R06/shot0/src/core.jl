# Gross and Sadowski (2001), Table 1.
# Rows represent 0,1,2 and columns represent polynomial powers 0 through 6.
const A_TABLE = [
    0.9105631445  0.6361281449   2.6861347891  -26.547362491   97.759208784  -159.59154087   91.297774084
   -0.3084016918  0.1860531159  -2.5030047259   21.419793629  -65.255885330    83.318680481 -33.746922930
   -0.0906148351  0.4527842806   0.5962700728   -1.7241829131  -4.1302112531   13.776631870  -8.6728470368
]

const B_TABLE = [
    0.7240946941  2.2382791861  -4.0025849485  -21.003576815   26.855641363  206.55133841  -355.60235612
   -0.5755498075  0.6995095521   3.8925673390  -17.215471648  192.67226447  -161.82646165  -165.20769346
    0.0976883116 -0.2557574982  -9.1558561530   20.642075974  -38.804430052   93.626774077  -29.666905585
]

univ_cst(q::NamedTuple) = (converged=true, a=copy(A_TABLE), b=copy(B_TABLE))

function _coefficients(table, m)
    r = (m-1)/m
    t = r*(m-2)/m
    return ntuple(i -> table[1,i]+r*table[2,i]+t*table[3,i], 7)
end

# All composition derivatives use independent mole fractions at fixed
# number density. Internal calls with complex arguments do not normalize x.
function _prepare(p, x, T)
    n = length(x)
    d = [p.s[i]*(1-0.12*exp(-3*p.e[i]/T)) for i in 1:n]
    v = zero(T + x[1])
    s0 = s1 = s2 = s3 = v
    e1 = e2 = v
    for i in 1:n
        u = x[i]*p.m[i]
        s0 += u
        s1 += u*d[i]
        s2 += u*d[i]^2
        s3 += u*d[i]^3
        for j in 1:n
            sij = (p.s[i]+p.s[j])/2
            eij = sqrt(p.e[i]*p.e[j])*(1-p.k[i,j])/T
            weight = u*x[j]*p.m[j]*sij^3
            e1 += weight*eij
            e2 += weight*eij^2
        end
    end
    c = (pi/6)*p.na*s3
    bhs = 3*s1*s2/(s0*s3)
    dhs = s2^3/(s0*s3^2)
    contact = [di*s2/(2*s3) for di in d]
    return (p=p, x=x, T=T, m=s0, c=c, bhs=bhs, dhs=dhs,
            contact=contact, e1=e1, e2=e2,
            a=_coefficients(A_TABLE,s0), b=_coefficients(B_TABLE,s0))
end

# Simultaneous Horner evaluation of I and d(eta*I)/deta.
@inline function _integral(a, eta)
    y = a[7]
    dy = 7*a[7]
    for j in 6:-1:1
        y = y*eta+a[j]
        dy = dy*eta+j*a[j]
    end
    return y,dy
end

@inline function _compressibility_terms(m,eta)
    u = 1-eta
    v = 2-eta
    c1 = inv(1 + m*(8*eta-2*eta^2)/u^4 +
             (1-m)*(20*eta-27*eta^2+12*eta^3-2*eta^4)/(u*v)^2)
    c2 = -c1^2*(m*(-4*eta^2+20*eta+8)/u^5 +
                (1-m)*(2*eta^3+12*eta^2-48*eta+40)/(u*v)^3)
    return c1,c2
end

# Dimensionless residual Helmholtz energy, Appendix A.3-A.19.
function _helm(w, rho)
    eta = w.c*rho
    u = 1-eta
    lu = log1p(-eta)
    hs = w.bhs*eta/u + w.dhs*eta/u^2 + (w.dhs-1)*lu
    hc = w.m*hs
    for i in eachindex(w.x)
        t = w.contact[i]*eta/u
        lng = log1p(t)+log1p(2*t)-lu
        hc -= w.x[i]*(w.p.m[i]-1)*lng
    end
    c1,_ = _compressibility_terms(w.m,eta)
    i1,_ = _integral(w.a,eta)
    i2,_ = _integral(w.b,eta)
    disp = -pi*w.p.na*rho*(2*i1*w.e1+w.m*c1*i2*w.e2)
    return hc+disp
end

# Explicit pressure derivative of the Helmholtz expression.
# g_ii = (1+t)(1+2t)/(1-eta), t = d_i*zeta_2/(2*(1-eta)).
@inline function _z(w,eta)
    u = 1-eta
    zhs = eta/u + w.bhs*eta/u^2 + w.dhs*eta^2*(3-eta)/u^3
    zhc = w.m*zhs
    for i in eachindex(w.x)
        t = w.contact[i]*eta/u
        dlogg = eta/u + (t/(1+t)+2*t/(1+2*t))/u
        zhc -= w.x[i]*(w.p.m[i]-1)*dlogg
    end
    c1,c2 = _compressibility_terms(w.m,eta)
    _,di1 = _integral(w.a,eta)
    i2,di2 = _integral(w.b,eta)
    n = w.p.na*eta/w.c
    zd = -pi*n*(2*di1*w.e1+w.m*(c1*di2+c2*eta*i2)*w.e2)
    return 1+zhc+zd
end

@inline _pr(w,eta) = eta*_z(w,eta)
@inline _pressure(w,eta) = _pr(w,eta)*w.p.rp*w.T/w.c
@inline _slope(w,eta) = imag(_pr(w,complex(eta,CS_STEP)))/CS_STEP
_meanmass(p,x) = sum(x[i]*p.mass[i] for i in eachindex(x))

function _check_eta(eta)
    _require(isfinite(eta) && 0 < eta < 1,
             "packing fraction must lie strictly between zero and one")
end

# Complex-step differentiation avoids subtracting nearly equal energies.
# In particular it includes the explicit derivative of x_i*(m_i-1)*ln(g_ii)
# that is missing from the printed A.35 but present in Cordier's code.
function _mu(w,rho,z)
    ar = _helm(w,rho)
    n = length(w.x)
    if n == 1
        return [ar+z-1],ar
    end
    grad = zeros(n)
    xx = complex.(w.x)
    for i in 1:n
        xx[i] = complex(w.x[i],CS_STEP)
        grad[i] = imag(_helm(_prepare(w.p,xx,w.T),rho))/CS_STEP
        xx[i] = complex(w.x[i],0.0)
    end
    weighted = sum(w.x[i]*grad[i] for i in 1:n)
    mu = [ar+(z-1)+grad[i]-weighted for i in 1:n]
    return mu,ar
end

function _fixed(w,rho)
    eta = w.c*rho
    _check_eta(eta)
    z = _z(w,eta)
    ar = _helm(w,rho)
    P = w.p.rp*w.T*rho*z
    all(isfinite,(z,ar,P)) || _fail("nonfinite fixed-density result")
    return (P=P,Z=z,ar=ar,eta=eta,rho=rho)
end

function _thermo(w,rho,z)
    z > 0 || _fail("nonpositive compressibility factor prevents real fugacity")
    mu,ar = _mu(w,rho,z)
    lnphi = mu .- log(z)
    wc = _prepare(w.p,w.x,complex(w.T,CS_STEP*w.T))
    tdat = imag(_helm(wc,rho))/CS_STEP
    hrt = -tdat + z-1
    sv = -tdat-ar
    sp = sv+log(z)
    grt = ar+z-1-log(z)
    all(isfinite,mu) && all(isfinite,lnphi) &&
        all(isfinite,(ar,hrt,sv,sp,grt)) || _fail("nonfinite state properties")
    return (mu=mu,ar=ar,lnphi=lnphi,hrt=hrt,sv=sv,sp=sp,grt=grt)
end

# Locate extrema of eta*Z and retain increasing, mechanically stable intervals.
function _turn(w,a,b)
    sa = _slope(w,a)
    for it in 1:55
        c = (a+b)/2
        sc = _slope(w,c)
        if (sa >= 0) == (sc >= 0)
            a = c
            sa = sc
        else
            b = c
        end
    end
    return (a+b)/2
end

function _branches(w)
    boundaries = Float64[0.0]
    old = 0.0
    sold = 1.0
    # A fine grid near zero also resolves extremely dilute spinodals.
    for j in 1:384
        t = j/384
        e = ETA_MAX*t*t
        s = _slope(w,e)
        isfinite(s) || _fail("nonfinite pressure derivative")
        if (s >= 0) != (sold >= 0)
            push!(boundaries,_turn(w,old,e))
        end
        old = e
        sold = s
    end
    push!(boundaries,ETA_MAX)
    intervals = Tuple{Float64,Float64}[]
    for j in 1:length(boundaries)-1
        a,b = boundaries[j],boundaries[j+1]
        if b > a && _slope(w,(a+b)/2) > 0
            push!(intervals,(a,b))
        end
    end
    return intervals
end

# Solve in dimensionless pressure. Track the best representable root even
# when the change in liquid density is below floating-point resolution.
function _root(w,interval,target)
    lo,hi = interval
    flo = _pr(w,lo)-target
    fhi = _pr(w,hi)-target
    if !isfinite(flo) || !isfinite(fhi) || flo > 0 || fhi < 0
        return nothing
    end
    flo == 0 && return lo
    fhi == 0 && return hi
    best = abs(flo) < abs(fhi) ? lo : hi
    err = min(abs(flo),abs(fhi))
    t = clamp(target,lo,hi)
    if !(lo < t < hi)
        t = (lo+hi)/2
    end
    for it in 1:100
        f = _pr(w,t)-target
        if abs(f) < err
            best,err = t,abs(f)
        end
        if abs(f) <= 2e-14*abs(target) || f == 0.0
            return t
        end
        if f < 0
            lo = t
        else
            hi = t
        end
        nextfloat(lo) >= hi && break
        s = _slope(w,t)
        trial = t-f/s
        if !isfinite(trial) || !(lo < trial < hi) || trial == t || it > 24
            trial = (lo+hi)/2
        end
        t = trial
    end
    if err > max(5e-14,2e-10*abs(target))
        return nothing
    end
    return best
end

function _roots(w,P,branches=_branches(w))
    target = P*w.c/(w.p.rp*w.T)
    result = Float64[]
    for interval in branches
        e = _root(w,interval,target)
        if e !== nothing && e > 0 && _slope(w,e) > 0
            if isempty(result) || abs(e-result[end]) > 1e-12
                push!(result,e)
            end
        end
    end
    isempty(result) && _fail("no mechanically stable density root below close packing")
    return result
end

function _solvept(w,P,phase)
    roots = _roots(w,P)
    if phase == "liquid"
        eta = roots[end]
    elseif phase == "vapor"
        eta = roots[1]
    else
        function g(e)
            r = e/w.c
            z = P/(w.p.rp*w.T*r)
            return _helm(w,r)+z-1-log(z)
        end
        eta = roots[argmin([g(e) for e in roots])]
    end
    rho = eta/w.c
    z = P/(w.p.rp*w.T*rho)
    residual = _pressure(w,eta)-P
    abs(residual) <= max(2e-5,1e-8*P) ||
        _fail("density inversion did not meet pressure tolerance")
    return (rho=rho,eta=eta,Z=z,P=P,nroots=length(roots),residual=residual)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at a specified positive molar density.
Negative calculated pressures remain available for inspecting the EOS.
"""
function evaluate_pressure(T_K,rho_mol_m3,x,m,sigma_A,epsilon_K,kij)
    T = _positive(T_K,"T_K")
    rho = _positive(rho_mol_m3,"rho_mol_m3")
    mv = _vector(m,"m")
    p = _model(mv,sigma_A,epsilon_K,ones(length(mv)),kij)
    xx = _composition(x,length(p.m))
    return _guard() do
        w = _prepare(p,xx,T)
        f = _fixed(w,rho)
        return (converged=true,P_Pa=f.P,Z=f.Z,Ares_J_mol=R*T*f.ar,
                rho_mol_m3=rho,eta=f.eta,
                mechanically_stable=_slope(w,f.eta)>0,
                within_close_packing=f.eta<=ETA_MAX)
    end
end

"""
    evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)

Return a homogeneous state. Sres_J_mol_K uses the supplied public table's
equal-density ideal-gas reference. Sres_PT_J_mol_K uses equal pressure.
"""
function evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)
    T = _positive(T_K,"T_K")
    P = _positive(P_Pa,"P_Pa")
    ph = _phase(phase)
    p = _model(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    xx = _composition(x,length(p.m))
    return _guard() do
        w = _prepare(p,xx,T)
        f = _solvept(w,P,ph)
        a = _thermo(w,f.rho,f.Z)
        return (converged=true,T_K=T,P_Pa=P,rho_mol_m3=f.rho,
                rho_kg_m3=f.rho*_meanmass(p,xx),Z=f.Z,
                Ares_J_mol=R*T*a.ar,Hres_J_mol=R*T*a.hrt,
                Sres_J_mol_K=R*a.sv,Sres_VT_J_mol_K=R*a.sv,
                Sres_PT_J_mol_K=R*a.sp,Gres_J_mol=R*T*a.grt,
                lnphi=a.lnphi,phi=exp.(a.lnphi),muskT_k=a.mu,
                eta=f.eta,phase=ph,root_count=f.nroots,
                pressure_residual_Pa=f.residual)
    end
end