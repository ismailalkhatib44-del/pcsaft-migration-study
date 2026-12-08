function _mixture(q)
    p = _nativeparams(q)
    x = _composition(q.x,length(p.m))
    return x,p
end

function _nativephase(q)
    return _phase(get(q,:phase,"liquid");stable=false)
end

function _nativefields(s,T; require_log=true)
    valid = s.Z > 0
    return (converged=valid || !require_log,T=T,T_K=T,P=s.P_Pa,Psaft=s.P_Pa,
            P_Pa=s.P_Pa,rho=s.rho_kg_m3,rho_MKSA=s.rho_kg_m3,
            rho_kg_m3=s.rho_kg_m3,rho_mol_m3=s.rho_mol_m3,
            eta=s.eta,Z=s.Z,muskT_k=s.muskT_k,ln_phi_k=s.lnphi,
            ln_phi=s.lnphi,lnphi=s.lnphi,a_res=s.Ares_J_mol,ares=s.Ares_J_mol,
            Ares_J_mol=s.Ares_J_mol,
            message=valid ? "" : "nonpositive Z, real log fugacity unavailable")
end

function P_pcsaft_rho(q::NamedTuple)
    x,p = _mixture(q)
    T = _positive(q.T_K,"T_K")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    s = _point(T,rho/sum(x .* p.M),x,p)
    return _nativefields(s,T;require_log=false)
end

function P_pcsaft_eta(q::NamedTuple)
    x,p = _mixture(q)
    T = _positive(q.T_K,"T_K")
    c = _model(T,x,p)
    if hasproperty(q,:eta)
        h = _checketa(_positive(q.eta,"eta"))
        n = h/c.fac
    else
        n = _positive(q.rho_kg_m3,"rho_kg_m3")/sum(x .* p.M)
    end
    return _nativefields(_point(T,n,x,p,c),T;require_log=false)
end

function pcsaft_rhoT(q::NamedTuple)
    _nativephase(q)
    x,p = _mixture(q)
    T = _positive(q.T_K,"T_K")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    return _nativefields(_point(T,rho/sum(x .* p.M),x,p),T)
end

function Zandmu_pcsaft_PT(q::NamedTuple)
    x,p = _mixture(q)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    s = _pt(T,P,x,p,_nativephase(q))
    return merge(_nativefields(s,T),
                 (root_count=s.root_count,relative_pressure_error=s.relative_pressure_error))
end

function pcsaft_PT(q::NamedTuple)
    x,p = _mixture(q)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    phase = _nativephase(q)
    s = _pt(T,P,x,p,phase)
    cal = _caloric(T,s.rho_mol_m3,x,p,s)
    # Preserve the historical optional output separately from A.46.
    # Titan freezes kij at the central T and differences dimensional
    # Helmholtz energies at fixed pressure.
    fixed = merge(p,(k=p.k .+ T .* p.dk,dk=zeros(size(p.dk))))
    t1,t2 = T*(1-1e-4),T*(1+1e-4)
    legacy = NaN
    legacy_ok = false
    try
        s1 = _pt(t1,P,x,fixed,phase)
        s2 = _pt(t2,P,x,fixed,phase)
        legacy = -(s2.Ares_J_mol-s1.Ares_J_mol)/((t2-t1)*p.ra)+s.Z-1
        legacy_ok = isfinite(legacy)
    catch err
        (err isa ErrorException || err isa DomainError) || rethrow()
    end
    return merge(_nativefields(s,T),cal,
                 (hressRT=legacy,hressRT_converged=legacy_ok,
                  hressRT_A46=cal.Hres_J_mol/(p.ra*T),
                  root_count=s.root_count,relative_pressure_error=s.relative_pressure_error))
end

function pcsaft_Prho(q::NamedTuple)
    _nativephase(q)
    x,p = _mixture(q)
    P = _positive(q.P_Pa,"P_Pa")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    n = rho/sum(x .* p.M)
    T = _temperature(P,n,x,p)
    s = _point(T,n,x,p)
    return merge(_nativefields(s,T),(relative_pressure_error=abs(s.P_Pa-P)/P,))
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    x,p = _mixture(q)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    f = _nativephase(q)
    t1,t2 = T*(1-1e-4),T*(1+1e-4)
    rho = _pt(T,P,x,p,f).rho_kg_m3
    r1 = _pt(t1,P,x,p,f).rho_kg_m3
    r2 = _pt(t2,P,x,p,f).rho_kg_m3
    a = -(r2-r1)/((t2-t1)*rho)
    isfinite(a) || throw(ErrorException("thermal expansion failed"))
    return (converged=true,alpha_V=a,rho=rho)
end

function pcsaft_demo(q::NamedTuple)
    base = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=1.5e5)
    vapor = pcsaft_PT(merge(base,(phase="vapor",)))
    liquid = pcsaft_PT(merge(base,(phase="liquid",)))
    tern = (species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],
            T_K=90.0,P_Pa=1.5e5,phase="liquid",cordier2021=true)
    ternary = pcsaft_PT(tern)
    inverse = pcsaft_Prho(merge(tern,(rho_kg_m3=ternary.rho,)))
    return (converged=true,vapor=vapor,liquid=liquid,ternary=ternary,
            rho=[vapor.rho,liquid.rho,ternary.rho],T_Prho=inverse.T,
            inverse=inverse)
end