function _native_phase(q)
    return _phase(get(q,:phase,"liquid");stable=false)
end

function _native_result(d,T,r; require_phi=true, pressure=nothing)
    p = _native_params(d,T)
    c = _prepare(T,d.x,p,TITAN)
    t = c.vol*r
    _check_eta(t)
    z = _Z(c,t)
    Pcalc = TITAN.Rp*T*r*z
    P = pressure === nothing ? Pcalc : pressure
    Z = pressure === nothing ? z : P/(TITAN.Rp*T*r)
    mu,a = _chemical(c,p,r,Z)
    A = TITAN.Ra*T*a
    all(isfinite,(Z,Pcalc,A)) && all(isfinite,mu) ||
        throw(ErrorException("nonfinite native EOS result"))
    lp = Z>0 ? mu .- log(Z) : fill(NaN,length(mu))
    valid = !require_phi || Z>0
    return (converged=valid,P=P,Psaft=Pcalc,T=T,rho=r*d.M,rho_MKSA=r*d.M,
            Z=Z,eta=t,muskT_k=mu,ln_phi_k=lp,ln_phi=lp,ares=A,a_res=A,
            rho_mol_m3=r,rho_kg_m3=r*d.M,T_K=T,P_Pa=P,
            Ares_J_mol=A,pressure_residual_Pa=Pcalc-P,
            message=valid ? "" : "Z is nonpositive, so real log fugacity is undefined")
end

function _pt(d,P,T,phase; fixed_k=nothing)
    p = _native_params(d,T)
    if fixed_k !== nothing
        p = merge(p,(k=fixed_k,))
    end
    c = _prepare(T,d.x,p,TITAN)
    s = _select(c,P,phase)
    return c,p,s
end

function P_pcsaft_rho(q::NamedTuple)
    d = _native_data(q)
    T = _positive(q.T_K,"T_K")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    return _native_result(d,T,rho/d.M;require_phi=false)
end

function P_pcsaft_eta(q::NamedTuple)
    d = _native_data(q)
    T = _positive(q.T_K,"T_K")
    p = _native_params(d,T)
    c = _prepare(T,d.x,p,TITAN)
    t = haskey(q,:eta) ? Float64(q.eta) :
        _positive(q.rho_kg_m3,"rho_kg_m3")*c.vol/d.M
    _check_eta(t)
    return _native_result(d,T,t/c.vol;require_phi=false)
end

function pcsaft_rhoT(q::NamedTuple)
    _native_phase(q)
    d = _native_data(q)
    T = _positive(q.T_K,"T_K")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    return _native_result(d,T,rho/d.M)
end

function Zandmu_pcsaft_PT(q::NamedTuple)
    d = _native_data(q)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    c,p,s = _pt(d,P,T,_native_phase(q))
    return merge(_native_result(d,T,s.rho;pressure=P),(root_count=s.nroots,))
end

function pcsaft_PT(q::NamedTuple)
    d = _native_data(q)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    phase = _native_phase(q)
    c,p,s = _pt(d,P,T,phase)
    state = _native_result(d,T,s.rho;pressure=P)
    cal = _caloric(c,p,s.rho,s.Z;dkdt=d.b .* 1.0e-4)
    # Preserve the optional source quantity independently of the
    # fixed-density thermodynamic enthalpy returned in cal.
    hlegacy = NaN
    if get(q,:compute_hressRT,true)
        dt = 1.0e-4*T
        c1,p1,s1 = _pt(d,P,T-dt,phase;fixed_k=p.k)
        c2,p2,s2 = _pt(d,P,T+dt,phase;fixed_k=p.k)
        A1 = SOURCE_R*(T-dt)*_alpha(c1,s1.rho)
        A2 = SOURCE_R*(T+dt)*_alpha(c2,s2.rho)
        hlegacy = -(A2-A1)/(2*dt*SOURCE_R)+s.Z-1
    end
    return merge(state,cal,(hressRT=hlegacy,root_count=s.nroots))
end

# Pressure inversion at constant mass density. Rebuild the interaction
# matrix at every trial T. The initial temperature is the source's 273 K.
function _invert_temperature(d,P,r)
    function residual(T)
        p = _native_params(d,T)
        c = _prepare(T,d.x,p,TITAN)
        t = r*c.vol
        if !(0<t<=ETA_MAX)
            return NaN
        end
        return _pressure(c,r)-P
    end
    t0 = 273.0
    f0 = residual(t0)
    for k in 1:60
        isfinite(f0) && break
        t0 *= 1.3
        f0 = residual(t0)
    end
    isfinite(f0) || throw(DomainError(r,"density outside available temperature domain"))
    tol = max(2.0e-9*P,1.0e-5)
    abs(f0)<=tol && return t0
    lo,hi = t0,t0
    fl,fh = f0,f0
    bracketed = false
    # Search outwards from the original seed, preferring the direction
    # indicated by normal positive thermal pressure response.
    for direction in (f0>0 ? -1 : 1, f0>0 ? 1 : -1)
        old,fo = t0,f0
        for k in 1:360
            t = old*(direction<0 ? 1/1.09 : 1.09)
            if t<1.0e-6 || t>1.0e10
                break
            end
            f = residual(t)
            if !isfinite(f)
                # Approach a packing-domain boundary without crossing it.
                a,b = old,t
                for j in 1:40
                    mid = (a+b)/2
                    if isfinite(residual(mid))
                        a = mid
                    else
                        b = mid
                    end
                end
                t = a
                f = residual(t)
                if t==old || !isfinite(f)
                    break
                end
            end
            abs(f)<=tol && return t
            if signbit(fo)!=signbit(f)
                if old<t
                    lo,hi,fl,fh = old,t,fo,f
                else
                    lo,hi,fl,fh = t,old,f,fo
                end
                bracketed = true
                break
            end
            old,fo = t,f
        end
        bracketed && break
    end
    bracketed || throw(ErrorException("could not bracket a positive temperature root"))
    best = abs(fl)<abs(fh) ? lo : hi
    besterr = min(abs(fl),abs(fh))
    for iter in 1:100
        t = (lo+hi)/2
        f = residual(t)
        isfinite(f) || throw(ErrorException("invalid temperature inversion intermediate"))
        if abs(f)<besterr
            best,besterr = t,abs(f)
        end
        abs(f)<=tol && return t
        if signbit(f)==signbit(fl)
            lo,fl = t,f
        else
            hi,fh = t,f
        end
        if hi-lo<=4*eps(t)
            break
        end
    end
    besterr<=max(1.0e-7*P,1.0e-4) ||
        throw(ErrorException("temperature inversion failed residual check"))
    return best
end

function pcsaft_Prho(q::NamedTuple)
    _native_phase(q)
    d = _native_data(q)
    P = _positive(q.P_Pa,"P_Pa")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    r = rho/d.M
    T = _invert_temperature(d,P,r)
    return _native_result(d,T,r;pressure=P)
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    d = _native_data(q)
    P = _positive(q.P_Pa,"P_Pa")
    T = _positive(q.T_K,"T_K")
    phase = _native_phase(q)
    dt = T*1.0e-4
    _,_,s = _pt(d,P,T,phase)
    _,_,sm = _pt(d,P,T-dt,phase)
    _,_,sp = _pt(d,P,T+dt,phase)
    v = -(sp.rho-sm.rho)/(2*dt*s.rho)
    isfinite(v) || throw(ErrorException("nonfinite thermal expansion coefficient"))
    return (converged=true,alpha_V=v,rho=s.rho*d.M)
end

# Source-compatible central differences of dimensional molar Helmholtz
# energy. Pressure evaluation does not require a real fugacity logarithm.
function cpcv_ssound(q::NamedTuple)
    d = _native_data(q)
    P = _positive(q.P_Pa,"P_Pa")
    T = _positive(q.T_K,"T_K")
    phase = _native_phase(q)
    c,p,s = _pt(d,P,T,phase)
    r = s.rho
    rho = r*d.M
    pd = 1.0e-3
    dt = T*pd
    cm = _prepare(T-dt,d.x,_native_params(d,T-dt),TITAN)
    cp = _prepare(T+dt,d.x,_native_params(d,T+dt),TITAN)
    for (context,rr) in ((c,r*(1+pd)),(c,r*(1-pd)),(cm,r),(cp,r))
        _check_eta(context.vol*rr)
    end
    A = SOURCE_R*T*_alpha(c,r)
    Am = SOURCE_R*(T-dt)*_alpha(cm,r)
    Ap = SOURCE_R*(T+dt)*_alpha(cp,r)
    att = (Ap-2*A+Am)/dt^2
    dp_r = _pressure(c,r*(1+pd))-_pressure(c,r*(1-pd))
    dp_r>0 || throw(DomainError(dp_r,"nonpositive isothermal stiffness"))
    kt = 2*pd/dp_r
    alpha = kt*(_pressure(cp,r)-_pressure(cm,r))/(2*dt)
    cp0 = sum(d.x[i]*_cp0(d.names[i],T) for i in eachindex(d.x))
    Cv = cp0-SOURCE_R-T*att
    # The historical code uses an unweighted arithmetic mean in Cp-Cv.
    arithmetic_mass = sum(d.mass)/length(d.mass)
    add = T*alpha^2/(kt*rho)
    Cp = Cv+add*arithmetic_mass
    corrected_cp = Cv+add*d.M
    speed2 = Cp/Cv/(kt*rho)
    corrected_speed2 = corrected_cp/Cv/(kt*rho)
    all(isfinite,(Cp,Cv,speed2,kt,alpha)) && speed2>=0 ||
        throw(DomainError(speed2,"sound speed has no finite real value"))
    return (converged=true,rho=rho,Cp=Cp,Cv=Cv,ssound=sqrt(speed2),
            Cp0_idealgas=cp0,k_T=kt,alpha=alpha,
            Cp_mole_weighted=corrected_cp,
            ssound_mole_weighted=corrected_speed2>=0 ? sqrt(corrected_speed2) : NaN)
end