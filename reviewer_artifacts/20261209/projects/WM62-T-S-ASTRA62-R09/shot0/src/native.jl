function _native_phase(q)
    _phase(get(q,:phase,"liquid");stable=false)
end

function _native_fields(s)
    s.converged || return s
    merge(s,(rho=s.rho_kg_m3,rho_MKSA=s.rho_kg_m3,T=s.T_K,
             P=s.P_Pa,Psaft=s.P_Pa,ln_phi_k=s.lnphi,ln_phi=s.lnphi,
             ares=s.Ares_J_mol,a_res=s.Ares_J_mol))
end

function _native_pt(T,P,x,p,ph)
    _native_fields(_state(T,P,x,p,ph,TITAN))
end

function Zandmu_pcsaft_PT(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    ph = _native_phase(q)
    names,x,p = _named(q)
    _native_pt(T,P,x,p,ph)
end

function pcsaft_PT(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    ph = _native_phase(q)
    names,x,p = _named(q)
    s = _native_pt(T,P,x,p,ph)
    s.converged || return s
    # Reproduce the optional legacy isobaric derivative of dimensional
    # residual Helmholtz energy, with interactions frozen at central T.
    fixed = Parameters(p.m,p.sigma,p.epsK,p.mass,p.a .+ T .* p.b,zeros(size(p.b)))
    t1,t2 = T*(1-1e-4),T*(1+1e-4)
    minus = _native_pt(t1,P,x,fixed,ph)
    plus = _native_pt(t2,P,x,fixed,ph)
    ok = minus.converged && plus.converged
    legacy = ok ? -(plus.ares-minus.ares)/((t2-t1)*SOURCE_R)+s.Z-1 : NaN
    merge(s,(hressRT=legacy,hressRT_converged=ok,
             hressRT_A46=s.Hres_J_mol/(SOURCE_R*T)))
end

function P_pcsaft_rho(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    r = _positive(q.rho_kg_m3,"rho_kg_m3")
    names,x,p = _named(q)
    rho = r/_mass(x,p)
    _native_fields(_properties(T,rho,x,p,TITAN))
end

function P_pcsaft_eta(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    e = _checketa(_positive(q.eta,"eta"))
    names,x,p = _named(q)
    c = _prepare(T,x,p,TITAN)
    _native_fields(_properties(T,e/c.vol,x,p,TITAN))
end

function pcsaft_rhoT(q::NamedTuple)
    _native_phase(q)
    s = P_pcsaft_rho(q)
    s.fugacity_defined && return s
    merge(s,(converged=false,reason="nonpositive Z makes log fugacity undefined"))
end

function pcsaft_Prho(q::NamedTuple)
    _native_phase(q)
    P = _positive(q.P_Pa,"P_Pa")
    r = _positive(q.rho_kg_m3,"rho_kg_m3")
    names,x,p = _named(q)
    rho = r/_mass(x,p)
    T = _temperature(P,rho,x,p,TITAN)
    T === nothing && return (converged=false,reason="temperature was not bracketed")
    s = _properties(T,rho,x,p,TITAN;target=P)
    if abs(s.P_Pa-P) > max(1e-7*P,1e-5)
        return (converged=false,reason="temperature inversion failed pressure closure")
    end
    _native_fields(merge(s,(P_Pa=P,pressure_error_Pa=s.P_Pa-P)))
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    ph = _native_phase(q)
    names,x,p = _named(q)
    t1,t2 = T*(1-1e-4),T*(1+1e-4)
    s = _native_pt(T,P,x,p,ph)
    a = _native_pt(t1,P,x,p,ph)
    b = _native_pt(t2,P,x,p,ph)
    if !(s.converged && a.converged && b.converged)
        return (converged=false,reason="thermal expansion density calculation failed")
    end
    alpha = -(b.rho-a.rho)/((t2-t1)*s.rho)
    (converged=isfinite(alpha),alpha_V=alpha,rho=s.rho)
end

function numerical_precision(q::NamedTuple)
    (converged=true,epsilon=eps(Float64),huge=floatmax(Float64),
     min_normal=floatmin(Float64),min_subnormal=nextfloat(0.0),
     precision_bits=precision(Float64),julia_version=string(VERSION))
end