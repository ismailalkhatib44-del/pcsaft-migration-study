function _native_failure(n,reason)
    return (converged=false,reason=reason,P=NaN,Psaft=NaN,T=NaN,rho=NaN,
            rho_MKSA=NaN,Z=NaN,eta=NaN,muskT_k=fill(NaN,n),
            ln_phi_k=fill(NaN,n),ln_phi=fill(NaN,n),ares=NaN,a_res=NaN,
            hressRT=NaN,hres_RT_corrected=NaN)
end

function _native_result(s)
    s.converged || return _native_failure(length(s.muskT_k),s.reason)
    return (converged=true,P=s.P_Pa,Psaft=s.P_Pa,T=s.T_K,
            rho=s.rho_kg_m3,rho_MKSA=s.rho_kg_m3,Z=s.Z,eta=s.eta,
            muskT_k=s.muskT_k,ln_phi_k=s.lnphi,ln_phi=s.lnphi,
            ares=s.Ares_J_mol,a_res=s.Ares_J_mol,
            hres_RT_corrected=s.hres_RT)
end

function _native_raw(c,T,x,rho)
    r = _raw(c,T,x,rho)
    mu = _chemical(c,T,x,rho,r.a,r.Z)
    all(isfinite,mu) || throw(DomainError(rho,"nonfinite chemical potential"))
    massrho = rho*_meanmass(c,x)
    return (converged=true,Psaft=r.P,P=r.P,T=T,rho=massrho,
            rho_MKSA=massrho,Z=r.Z,eta=r.eta,muskT_k=mu,ares=r.A,a_res=r.A)
end

function P_pcsaft_rho(q::NamedTuple)
    c,x = _named_model(q;allow_override=true)
    T = _positive(q.T_K,"T_K")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")/_meanmass(c,x)
    return _native_raw(c,T,x,rho)
end

function P_pcsaft_eta(q::NamedTuple)
    c,x = _named_model(q;allow_override=true)
    T = _positive(q.T_K,"T_K")
    e = _check_eta(_positive(q.eta,"eta"))
    p = _prepare(c,T,x)
    return _native_raw(c,T,x,e/p.v)
end

function pcsaft_rhoT(q::NamedTuple)
    _native_phase(q)
    c,x = _named_model(q)
    T = _positive(q.T_K,"T_K")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")/_meanmass(c,x)
    r = _native_raw(c,T,x,rho)
    if r.Z <= 0
        return merge(r,(converged=false,reason="nonpositive Z prevents real log fugacity",
                        ln_phi_k=fill(NaN,length(x)),ln_phi=fill(NaN,length(x))))
    end
    lp = r.muskT_k .- log(r.Z)
    return merge(r,(ln_phi_k=lp,ln_phi=lp))
end

function Zandmu_pcsaft_PT(q::NamedTuple)
    ph = _native_phase(q)
    c,x = _named_model(q;allow_override=true)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    return _native_result(_state(c,T,P,x,ph))
end

function pcsaft_PT(q::NamedTuple)
    ph = _native_phase(q)
    c,x = _named_model(q)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    main = _state(c,T,P,x,ph)
    main.converged || return _native_failure(length(x),main.reason)
    result = _native_result(main)
    # Reproduce the optional source output including its fixed-pressure
    # derivative of dimensional Ares and frozen central k_ij.
    frozen = _freeze(c,T)
    t1,t2 = T*(1-1.0e-4),T*(1+1.0e-4)
    r1 = _density(_prepare(frozen,t1,x),P,ph)
    r2 = _density(_prepare(frozen,t2,x),P,ph)
    if !(isfinite(r1) && isfinite(r2))
        return merge(result,(converged=false,hressRT=NaN,
                     reason="source enthalpy difference could not be evaluated"))
    end
    a1 = _raw(frozen,t1,x,r1).A
    a2 = _raw(frozen,t2,x,r2).A
    h = -(a2-a1)/((t2-t1)*c.re) + main.Z-1
    return merge(result,(converged=isfinite(h),hressRT=h))
end

function _inverse_native(q, override)
    _native_phase(q)
    c,x = _named_model(q;allow_override=override)
    P = _positive(q.P_Pa,"P_Pa")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")/_meanmass(c,x)
    T = _temperature(c,x,P,rho)
    isfinite(T) || return _native_failure(length(x),"temperature root not bracketed or not converged")
    return _native_result(_properties(c,T,x,rho))
end

pcsaft_Prho(q::NamedTuple) = _inverse_native(q,false)
Zandmu_pcsaft_Prho(q::NamedTuple) = _inverse_native(q,true)

function alphaV(q::NamedTuple)
    ph = _native_phase(q)
    c,x = _named_model(q)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    t1,t2 = T*(1-1.0e-4),T*(1+1.0e-4)
    r = _density(_prepare(c,T,x),P,ph)
    r1 = _density(_prepare(c,t1,x),P,ph)
    r2 = _density(_prepare(c,t2,x),P,ph)
    if !all(isfinite,(r,r1,r2))
        return (converged=false,alpha_V=NaN,reason="missing density root")
    end
    a = -(r2-r1)/(r*(t2-t1))
    return (converged=isfinite(a),alpha_V=a,rho=r*_meanmass(c,x))
end