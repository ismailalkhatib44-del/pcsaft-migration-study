# The named interfaces use the pressure and molar-energy constants of
# mod_pcsaft.f08 independently, preserving the original rounding.
function _native_pt(data,x,T,P,ph; frozen_model=nothing)
    p = frozen_model === nothing ? _named_model(data,T) : frozen_model
    w = _prepare(p,x,T)
    f = _solvept(w,P,ph)
    mu,ar = _mu(w,f.rho,f.Z)
    all(isfinite,mu) && isfinite(ar) || _fail("invalid chemical potential")
    return (converged=true,rho=f.rho*_meanmass(p,x),rho_mol_m3=f.rho,
            Z=f.Z,eta=f.eta,muskT_k=mu,ln_phi_k=mu .- log(f.Z),
            ares=p.ra*T*ar,a_res=p.ra*T*ar,P=P,T=T,
            pressure_residual_Pa=f.residual,root_count=f.nroots)
end

function Zandmu_pcsaft_PT(q::NamedTuple)
    data,x = _mixture(q)
    T,P = _positive(q.T_K,"T_K"),_positive(q.P_Pa,"P_Pa")
    ph = _native_phase(q)
    return _guard() do
        _native_pt(data,x,T,P,ph)
    end
end

function pcsaft_PT(q::NamedTuple)
    data,x = _mixture(q)
    T,P = _positive(q.T_K,"T_K"),_positive(q.P_Pa,"P_Pa")
    ph = _native_phase(q)
    return _guard() do
        p = _named_model(data,T)
        f = _native_pt(data,x,T,P,ph;frozen_model=p)
        # Preserve the source's optional hressRT, including the frozen
        # interaction matrix and constant-pressure derivative of molar Ares.
        t1,t2 = T*(1-1e-4),T*(1+1e-4)
        a1 = _native_pt(data,x,t1,P,ph;frozen_model=p).ares
        a2 = _native_pt(data,x,t2,P,ph;frozen_model=p).ares
        hlegacy = -(a2-a1)/(t2-t1)/p.ra + f.Z-1
        # Also expose the independently differentiated A.46 definition.
        w = _prepare(p,x,T)
        hcorrect = _thermo(w,f.rho_mol_m3,f.Z).hrt
        return merge(f,(hressRT=hlegacy,hres_RT=hcorrect,
                        Hres_J_mol=p.ra*T*hcorrect))
    end
end

function _native_fixed(data,x,T,rhomass)
    p = _named_model(data,T)
    rho = rhomass/_meanmass(p,x)
    w = _prepare(p,x,T)
    f = _fixed(w,rho)
    mu,ar = _mu(w,rho,f.Z)
    all(isfinite,mu) || _fail("nonfinite chemical potential")
    return (converged=true,Psaft=f.P,P=f.P,Z=f.Z,eta=f.eta,
            rho=rhomass,rho_MKSA=rhomass,rho_mol_m3=rho,T=T,
            muskT_k=mu,ares=p.ra*T*ar,a_res=p.ra*T*ar,
            within_close_packing=f.eta<=ETA_MAX)
end

function P_pcsaft_rho(q::NamedTuple)
    data,x = _mixture(q)
    T = _positive(q.T_K,"T_K")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    return _guard() do
        _native_fixed(data,x,T,rho)
    end
end

function P_pcsaft_eta(q::NamedTuple)
    data,x = _mixture(q)
    T,eta = _positive(q.T_K,"T_K"),_positive(q.eta,"eta")
    _check_eta(eta)
    p = _named_model(data,T)
    w = _prepare(p,x,T)
    return _guard() do
        _native_fixed(data,x,T,eta/w.c*_meanmass(p,x))
    end
end

function pcsaft_rhoT(q::NamedTuple)
    _native_phase(q)
    f = P_pcsaft_rho(q)
    f.converged || return f
    if f.Z <= 0
        return merge(f,(converged=false,ln_phi_k=fill(NaN,length(f.muskT_k)),
                        message="ln_phi_k is undefined for Z <= 0"))
    end
    return merge(f,(ln_phi_k=f.muskT_k .- log(f.Z),))
end

# Correct the uninitialized T used for kij in the original Prho routine.
# Invert pressure directly and recompute interactions at every trial T.
function _temperature(data,x,P,rhomass)
    function objective(T)
        p = _named_model(data,T)
        w = _prepare(p,x,T)
        eta = w.c*rhomass/_meanmass(p,x)
        if !(0 < eta < 1)
            return NaN
        end
        return _pressure(w,eta)-P
    end
    t = 273.0
    tol = max(1e-6,1e-11*P)
    for it in 1:40
        f = objective(t)
        !isfinite(f) && break
        abs(f) <= tol && return t
        h = t*1e-5
        slope = (objective(t+h)-objective(t-h))/(2*h)
        if !isfinite(slope) || slope <= 0
            break
        end
        proposed = t-f/slope
        if !isfinite(proposed) || proposed <= 0
            proposed = t/2
        end
        proposed == t && break
        t = proposed
    end
    # Bracket from the high-temperature side to avoid low-temperature
    # mathematical roots with negative thermal pressure slope.
    hi = 273.0
    fhi = objective(hi)
    for j in 1:60
        isfinite(fhi) && fhi >= 0 && break
        hi *= 2
        fhi = objective(hi)
    end
    isfinite(fhi) && fhi >= 0 || _fail("temperature could not be bracketed")
    abs(fhi) <= tol && return hi
    for j in 1:240
        lo = hi/1.15
        flo = objective(lo)
        if isfinite(flo) && flo <= 0
            for it in 1:100
                mid = (lo+hi)/2
                fm = objective(mid)
                isfinite(fm) || _fail("invalid pressure during temperature inversion")
                if abs(fm) <= tol
                    return mid
                elseif fm > 0
                    hi = mid
                else
                    lo = mid
                end
            end
            mid = (lo+hi)/2
            abs(objective(mid)) <= max(2e-5,1e-8*P) && return mid
            _fail("temperature inversion did not meet pressure tolerance")
        end
        isfinite(flo) || break
        hi = lo
        fhi = flo
    end
    _fail("no positive temperature root found")
end

function pcsaft_Prho(q::NamedTuple)
    _native_phase(q)
    data,x = _mixture(q)
    P = _positive(q.P_Pa,"P_Pa")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    return _guard() do
        T = _temperature(data,x,P,rho)
        f = _native_fixed(data,x,T,rho)
        f.Z > 0 || _fail("nonpositive Z after temperature inversion")
        return merge(f,(ln_phi_k=f.muskT_k .- log(f.Z),
                        pressure_residual_Pa=f.P-P))
    end
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    data,x = _mixture(q)
    T,P = _positive(q.T_K,"T_K"),_positive(q.P_Pa,"P_Pa")
    ph = _native_phase(q)
    return _guard() do
        t1,t2 = T*(1-1e-4),T*(1+1e-4)
        rho = _native_pt(data,x,T,P,ph).rho
        r1 = _native_pt(data,x,t1,P,ph).rho
        r2 = _native_pt(data,x,t2,P,ph).rho
        alpha = -(r2-r1)/(t2-t1)/rho
        isfinite(alpha) || _fail("nonfinite expansion coefficient")
        return (converged=true,alpha_V=alpha,rho=rho)
    end
end