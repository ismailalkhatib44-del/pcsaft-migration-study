# Source-compatible wrappers. The internal coordinate is always mol/m^3.
function _native_phase(q)
    return _phase(q.phase;stable=false)
end

function _native_result(s)
    return (converged=true,P=s.P_Pa,Psaft=s.P_Pa,P_Pa=s.P_Pa,
            T_K=s.T_K,T=s.T_K,rho=s.rho_kg_m3,rho_MKSA=s.rho_kg_m3,
            rho_kg_m3=s.rho_kg_m3,rho_mol_m3=s.rho_mol_m3,
            Z=s.Z,eta=s.eta,muskT_k=s.muskT_k,ln_phi_k=s.lnphi,
            ln_phi=s.lnphi,lnphi=s.lnphi,
            ares=s.Ares_J_mol,a_res=s.Ares_J_mol,Ares_J_mol=s.Ares_J_mol,
            Hres_J_mol=s.Hres_J_mol,Sres_J_mol_K=s.Sres_J_mol_K,
            Sres_PT_J_mol_K=s.Sres_PT_J_mol_K,
            hressRT_corrected=s.Hres_over_RT)
end

function _native_atpressure(T,P,x,p,ph)
    s = _atpressure(T,P,x,p,ph)
    return _native_result(merge(s,(T_K=T,)))
end

function _native_direct(c,e)
    b = _basic(c,e)
    mu = _chemical(c,e,b.Z,b.a)
    all(isfinite,mu) || throw(ErrorException("nonfinite chemical potential"))
    rho = b.rho_mol_m3*_mass(c.p,c.x)
    return (converged=true,Psaft=b.P_Pa,P=b.P_Pa,P_Pa=b.P_Pa,
            T=c.T,T_K=c.T,Z=b.Z,eta=e,rho=rho,rho_MKSA=rho,
            rho_kg_m3=rho,rho_mol_m3=b.rho_mol_m3,
            muskT_k=mu,ares=b.Ares_J_mol,a_res=b.Ares_J_mol,
            Ares_J_mol=b.Ares_J_mol)
end

function P_pcsaft_rho(q::NamedTuple)
    _,x,p = _named_model(q;allow_k=true)
    T = _positive(q.T_K,"T_K")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    c = _prepare(T,x,p)
    return _native_direct(c,rho/_mass(p,x)*c.scale)
end

function P_pcsaft_eta(q::NamedTuple)
    _,x,p = _named_model(q;allow_k=true)
    T = _positive(q.T_K,"T_K")
    c = _prepare(T,x,p)
    e = haskey(q,:eta) ? _positive(q.eta,"eta") :
        _positive(q.rho_kg_m3,"rho_kg_m3")/_mass(p,x)*c.scale
    return _native_direct(c,e)
end

function pcsaft_rhoT(q::NamedTuple)
    _native_phase(q)
    _,x,p = _named_model(q)
    T = _positive(q.T_K,"T_K")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    c = _prepare(T,x,p)
    e = rho/_mass(p,x)*c.scale
    _valid_eta(e)
    if _z(c,e) <= 0
        out = _native_direct(c,e)
        logs = fill(NaN,length(x))
        return merge(out,(converged=false,ln_phi_k=logs,ln_phi=logs,lnphi=logs,
                          reason="nonpositive Z prevents real log fugacity"))
    end
    return _native_result(merge(_state(c,e),(T_K=T,)))
end

function Zandmu_pcsaft_PT(q::NamedTuple)
    ph = _native_phase(q)
    _,x,p = _named_model(q;allow_k=true)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    return _native_atpressure(T,P,x,p,ph)
end

# Source optional output hressRT differentiates dimensional Ares on
# an isobar with frozen kij. Preserve that observable separately from
# the thermodynamic residual enthalpy returned by _state.
function _source_enthalpy(T,P,x,p,ph,Z)
    fixed = merge(p,(k0=p.k0 .+ T .* p.kt,kt=zeros(size(p.kt))))
    t1,t2 = T*(1-1e-4),T*(1+1e-4)
    c1,c2 = _prepare(t1,x,fixed),_prepare(t2,x,fixed)
    e1,e2 = _select(c1,P,ph),_select(c2,P,ph)
    a1 = _ares(c1,e1)*p.units.R*t1
    a2 = _ares(c2,e2)*p.units.R*t2
    return -(a2-a1)/(t2-t1)/p.units.R+Z-1
end

function pcsaft_PT(q::NamedTuple)
    ph = _native_phase(q)
    _,x,p = _named_model(q)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    out = _native_atpressure(T,P,x,p,ph)
    h = _source_enthalpy(T,P,x,p,ph,out.Z)
    isfinite(h) || throw(ErrorException("source isobaric enthalpy difference failed"))
    return merge(out,(hressRT=h,pressure_residual_Pa=out.P-P))
end

function _native_inversion(q,allow_k)
    _native_phase(q)
    _,x,p = _named_model(q;allow_k=allow_k)
    P = _positive(q.P_Pa,"P_Pa")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    molrho = rho/_mass(p,x)
    T = _temperature_root(P,molrho,x,p)
    c = _prepare(T,x,p)
    s = _state(c,molrho*c.scale)
    out = _native_result(merge(s,(T_K=T,)))
    return merge(out,(pressure_residual_Pa=out.P-P,))
end

pcsaft_Prho(q::NamedTuple) = _native_inversion(q,false)
Zandmu_pcsaft_Prho(q::NamedTuple) = _native_inversion(q,true)

function _mass_density(T,P,x,p,ph)
    c = _prepare(T,x,p)
    return _select(c,P,ph)/c.scale*_mass(p,x)
end

function alphaV(q::NamedTuple)
    ph = _native_phase(q)
    _,x,p = _named_model(q)
    P = _positive(q.P_Pa,"P_Pa")
    T = _positive(q.T_K,"T_K")
    rho = _mass_density(T,P,x,p,ph)
    t1,t2 = T*(1-1e-4),T*(1+1e-4)
    r1 = _mass_density(t1,P,x,p,ph)
    r2 = _mass_density(t2,P,x,p,ph)
    alpha = -(r2-r1)/(t2-t1)/rho
    isfinite(alpha) || throw(ErrorException("thermal expansion difference failed"))
    return (converged=true,alpha_V=alpha,rho=rho)
end