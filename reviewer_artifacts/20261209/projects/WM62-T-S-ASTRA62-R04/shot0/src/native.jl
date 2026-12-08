# Native entry points use mass density in kg/m^3 and the constants
# of mod_pcsaft.f08. All component arrays retain the input order.

function _native_inputs(q)
    f,x,names = _named(q)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    ph = _phase(q.phase)
    return f,x,names,T,P,ph
end

function _rho_values(f,x,T,rhom; require_log=true)
    mass = sum(x .* f.mass)
    rho = rhom/mass
    s = _prepare(f,T,x)
    r = _raw(f,T,x,rho,s)
    mu = _chemical(f,T,x,rho,s,r.Z,r.ar)
    all(isfinite,mu) || throw(SolveFailure("nonfinite residual chemical potential"))
    validlog = r.Z>0
    lp = validlog ? mu .- log(r.Z) : fill(NaN,length(x))
    ok = validlog || !require_log
    return (converged=ok,Psaft=r.P,P=r.P,P_Pa=r.P,T=T,T_K=T,
            rho=rhom,rho_MKSA=rhom,rho_kg_m3=rhom,rho_mol_m3=rho,
            Z=r.Z,muskT_k=mu,ln_phi_k=lp,ln_phi=lp,lnphi=lp,
            ares=r.A,a_res=r.A,Ares_J_mol=r.A,eta=r.eta,
            fugacity_defined=validlog,
            message=validlog ? "" : "nonpositive Z makes real log fugacity undefined")
end

function P_pcsaft_rho(q::NamedTuple)
    f,x,_ = _named(q)
    T = _positive(q.T_K,"T_K")
    rhom = _positive(q.rho_kg_m3,"rho_kg_m3")
    return _safe(() -> _rho_values(f,x,T,rhom;require_log=false))
end

function P_pcsaft_eta(q::NamedTuple)
    f,x,_ = _named(q)
    T = _positive(q.T_K,"T_K")
    s = _prepare(f,T,x)
    if haskey(q,:eta)
        eta = _positive(q.eta,"eta")
        _checketa(eta)
        rhom = eta/s.c*sum(x .* f.mass)
    else
        rhom = _positive(q.rho_kg_m3,"rho_kg_m3")
    end
    return _safe(() -> _rho_values(f,x,T,rhom;require_log=false))
end

function pcsaft_rhoT(q::NamedTuple)
    f,x,_ = _named(q)
    _phase(q.phase)
    T = _positive(q.T_K,"T_K")
    rhom = _positive(q.rho_kg_m3,"rho_kg_m3")
    return _safe(() -> _rho_values(f,x,T,rhom))
end

function _native_pt(f,x,T,P,ph; source_h=true)
    st = _state(f,T,P,x,ph)
    out = (converged=true,rho=st.rho_kg_m3,rho_kg_m3=st.rho_kg_m3,
           rho_mol_m3=st.rho_mol_m3,P=P,P_Pa=P,T=T,T_K=T,Z=st.Z,
           muskT_k=st.muskT_k,ln_phi_k=st.lnphi,ln_phi=st.lnphi,
           lnphi=st.lnphi,eta=st.eta,ares=st.Ares_J_mol,a_res=st.Ares_J_mol,
           Ares_J_mol=st.Ares_J_mol,Hres_J_mol=st.Hres_J_mol,
           Sres_J_mol_K=st.Sres_J_mol_K,hres_RT=st.hres_RT,
           density_roots_mol_m3=st.density_roots_mol_m3)
    if source_h
        # Preserve the actual optional output of pcsaft_PT. The source
        # differentiates dimensional A at constant P with frozen kij.
        fixed = _fixed_interactions(f,T)
        t1,t2 = T*(1-1e-4),T*(1+1e-4)
        r1 = _ptroot(fixed,t1,P,x,ph)
        r2 = _ptroot(fixed,t2,P,x,ph)
        a1,a2 = f.ra*t1*r1.ar,f.ra*t2*r2.ar
        hlegacy = -(a2-a1)/(t2-t1)/f.ra+st.Z-1
        isfinite(hlegacy) || throw(SolveFailure("nonfinite native enthalpy difference"))
        return merge(out,(hressRT=hlegacy,))
    end
    return out
end

function pcsaft_PT(q::NamedTuple)
    f,x,_,T,P,ph = _native_inputs(q)
    return _safe(() -> _native_pt(f,x,T,P,ph))
end

function Zandmu_pcsaft_PT(q::NamedTuple)
    f,x,_,T,P,ph = _native_inputs(q)
    return _safe(() -> _native_pt(f,x,T,P,ph;source_h=false))
end

function _temperature_root(f,x,P,rhom)
    rho = rhom/sum(x .* f.mass)
    function residual(T)
        s = _prepare(f,T,x)
        eta = s.c*rho
        if !(0 < eta <= ETA_MAX)
            return NaN
        end
        return f.rp*T*rho*_Z(s,eta)-P
    end
    # Search on both sides of the original initialization. Rebuild
    # temperature-dependent interaction coefficients at every trial.
    t0 = 273.0
    candidates = Float64[]
    for j in -100:100
        push!(candidates,t0*2.0^(j/8))
    end
    ideal = P/(rho*f.rp)
    if isfinite(ideal) && ideal>0
        append!(candidates,[ideal/2,ideal,2*ideal])
    end
    sort!(candidates)
    unique!(candidates)
    brackets = Tuple{Float64,Float64}[]
    prevt,prevf = 0.0,NaN
    for t in candidates
        t > 0 && isfinite(t) || continue
        val = residual(t)
        if isfinite(val)
            val==0 && return t
            if isfinite(prevf) && signbit(prevf)!=signbit(val)
                push!(brackets,(prevt,t))
            elseif !isfinite(prevf) && prevt>0
                # Recover the physical packing boundary when a regular
                # grid interval begins outside it.
                a,b = prevt,t
                for k in 1:55
                    mid = (a+b)/2
                    if isfinite(residual(mid))
                        b = mid
                    else
                        a = mid
                    end
                end
                fb = residual(b)
                if isfinite(fb) && signbit(fb)!=signbit(val)
                    push!(brackets,(b,t))
                end
            end
        end
        prevt,prevf = t,val
    end
    isempty(brackets) && throw(SolveFailure("no positive temperature root bracket was found"))
    roots = [_bisect(residual,a,b) for (a,b) in brackets]
    roots = filter(t -> abs(residual(t)) <= max(P*1e-8,1e-5),roots)
    isempty(roots) && throw(SolveFailure("temperature root failed the pressure residual check"))
    # Ordinary fluid isochore solutions have positive thermal pressure
    # slope. Prefer the one connected most closely to the source seed.
    increasing = filter(t -> residual(t*(1+1e-6)) > residual(t*(1-1e-6)),roots)
    pool = isempty(increasing) ? roots : increasing
    return pool[argmin(abs.(log.(pool ./ t0)))]
end

function pcsaft_Prho(q::NamedTuple)
    f,x,_ = _named(q)
    _phase(q.phase)
    P = _positive(q.P_Pa,"P_Pa")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    return _safe() do
        T = _temperature_root(f,x,P,rho)
        r = _rho_values(f,x,T,rho)
        return merge(r,(P_input=P,pressure_residual_Pa=r.P-P))
    end
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    f,x,_,T,P,ph = _native_inputs(q)
    return _safe() do
        t1,t2 = T*(1-1e-4),T*(1+1e-4)
        m = sum(x .* f.mass)
        rho = _ptroot(f,T,P,x,ph).rho*m
        rho1 = _ptroot(f,t1,P,x,ph).rho*m
        rho2 = _ptroot(f,t2,P,x,ph).rho*m
        alpha = -(rho2-rho1)/((t2-t1)*rho)
        isfinite(alpha) || throw(SolveFailure("nonfinite expansion coefficient"))
        return (converged=true,alpha_V=alpha,rho=rho)
    end
end

function cpcv_ssound(q::NamedTuple)
    f,x,names,T,P,ph = _native_inputs(q)
    cp0 = sum(x[i]*_cp0(names[i],T) for i in eachindex(x))
    return _safe() do
        root = _ptroot(f,T,P,x,ph)
        rho = root.rho
        mw = sum(x .* f.mass)
        rhom = rho*mw
        pd = 1.0e-3
        t1,t2 = T*(1-pd),T*(1+pd)
        center = _raw(f,T,x,rho,root.s)
        lowt = _raw(f,t1,x,rho)
        hight = _raw(f,t2,x,rho)
        lowr = _raw(f,T,x,rho*(1-pd),root.s)
        highr = _raw(f,T,x,rho*(1+pd),root.s)
        att = (hight.A-2*center.A+lowt.A)/(T*pd)^2
        kT = 2*pd/(highr.P-lowr.P)
        alpha = kT*(hight.P-lowt.P)/(2*T*pd)
        cv = cp0-f.ra-T*att
        # Source compatibility uses an arithmetic mean here.
        arithmetic = sum(f.mass)/length(f.mass)
        cp = cv+T*alpha^2*arithmetic/(kT*rhom)
        cpweighted = cv+T*alpha^2*mw/(kT*rhom)
        v2 = cp/(cv*kT*rhom)
        v2weighted = cpweighted/(cv*kT*rhom)
        if !all(isfinite,(kT,alpha,cv,cp,v2)) || kT<=0 || v2<0
            throw(SolveFailure("heat-capacity or sound-speed expression is singular or non-real"))
        end
        return (converged=true,rho=rhom,Cp=cp,Cv=cv,ssound=sqrt(v2),
                Cp0_idealgas=cp0,Cv0_idealgas=cp0-f.ra,
                k_T=kT,alpha=alpha,aP_TT=att,
                Cp_mole_weighted=cpweighted,
                ssound_mole_weighted=v2weighted>=0 ? sqrt(v2weighted) : NaN,
                positive_heat_capacities=cp>0 && cv>0)
    end
end