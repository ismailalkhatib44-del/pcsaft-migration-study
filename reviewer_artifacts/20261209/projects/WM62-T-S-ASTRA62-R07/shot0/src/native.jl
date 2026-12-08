function _native_fields(s)
    return merge(s,(rho=s.rho_kg_m3,rho_MKSA=s.rho_kg_m3,
        P=s.P_Pa,Psaft=s.P_Pa,T=s.T_K,ares=s.Ares_J_mol,
        a_res=s.Ares_J_mol,ln_phi=s.lnphi))
end

function P_pcsaft_rho(q::NamedTuple)
    p,x = _native_input(q;lowlevel=true)
    T = _positive(q.T_K,"T_K")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    r = rho/sum(x .* p.mass)
    return _guard(() -> _native_fields(_full(_prepare(T,x,p),r,p;require_log=false)))
end

function P_pcsaft_eta(q::NamedTuple)
    p,x = _native_input(q;lowlevel=true)
    T = _positive(q.T_K,"T_K")
    e = _check_eta(_positive(q.eta,"eta"))
    c = _prepare(T,x,p)
    return _guard(() -> _native_fields(_full(c,e/c.volume,p;require_log=false)))
end

function pcsaft_rhoT(q::NamedTuple)
    _phase(q.phase)
    s = P_pcsaft_rho(q)
    if s.converged && s.Z <= 0
        return merge(s,(converged=false,message="nonpositive Z prevents real ln_phi_k"))
    end
    return s
end

function Zandmu_pcsaft_PT(q::NamedTuple)
    p,x = _native_input(q;lowlevel=true)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    ph = _phase(q.phase)
    return _guard(() -> _native_fields(_state(T,P,x,p,ph)))
end

# Source-compatible optional enthalpy. Its derivative is evaluated along
# an isobar, using dimensional Ares and freezing the central interaction.
function _legacy_h(T,P,x,p,ph,z)
    h = 1e-4
    t1,t2 = T*(1-h),T*(1+h)
    k = p.a .+ (1e-4*T) .* p.b
    c1 = _prepare(t1,x,p;frozen_k=k)
    c2 = _prepare(t2,x,p;frozen_k=k)
    r1 = _density(c1,P,ph)
    r2 = _density(c2,P,ph)
    a1 = R_gas*t1*_a(c1,r1)
    a2 = R_gas*t2*_a(c2,r2)
    return -(a2-a1)/(t2-t1)/R_gas + z-1
end

function pcsaft_PT(q::NamedTuple)
    p,x = _native_input(q)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    ph = _phase(q.phase)
    return _guard() do
        s = _native_fields(_state(T,P,x,p,ph))
        h = _legacy_h(T,P,x,p,ph,s.Z)
        isfinite(h) || throw(SolveError("nonfinite source enthalpy"))
        merge(s,(hressRT=h,hressRT_corrected=s.hres_RT,))
    end
end

function _temperature(P,r,x,p)
    function residual(t)
        c = _prepare(t,x,p)
        e = r*c.volume
        if !(0 < e <= ETA_MAX)
            return NaN
        end
        return _pressure(c,r)-P
    end
    # Preserve the 273 K source initial guess. Newton uses the derivative
    # of the actual pressure residual, including k(T).
    t = 273.0
    for j in 1:80
        f = residual(t)
        isfinite(f) || break
        abs(f) <= max(1e-8*P,1e-6) && return t,j
        h = 1e-5*t
        df = (residual(t+h)-residual(t-h))/(2*h)
        isfinite(df) && df != 0 || break
        dt = clamp(-f/df,-0.8*t,3*t)
        found = false
        for k in 1:24
            tn = t+dt
            fn = residual(tn)
            if isfinite(fn) && abs(fn) < abs(f)
                t = tn
                found = true
                break
            end
            dt *= 0.5
        end
        found || break
    end
    # Find all visible sign changes and prefer the root nearest the original
    # initial temperature. This inversion has no independent density branch.
    lo = min(1.0,minimum(p.epsilon)*0.001,P/(r*p.units.pressure)*0.01)
    hi = max(5000.0,maximum(p.epsilon)*20,10*P/(r*p.units.pressure))
    lo > 0 && isfinite(hi) || throw(SolveError("temperature search range invalid"))
    lastt = lo
    lastf = residual(lo)
    candidates = Float64[]
    for tnew in exp.(range(log(lo),log(hi);length=481))
        f = residual(tnew)
        if isfinite(f) && isfinite(lastf)
            if f == 0
                push!(candidates,tnew)
            elseif lastf == 0
                push!(candidates,lastt)
            elseif signbit(f) != signbit(lastf)
                push!(candidates,_bisect(residual,lastt,tnew))
            end
        end
        lastt,lastf = tnew,f
    end
    isempty(candidates) && throw(SolveError("could not bracket temperature at the given density"))
    t = candidates[argmin(abs.(candidates .- 273.0))]
    abs(residual(t)) <= max(1e-7*P,1e-5) ||
        throw(SolveError("temperature inversion residual exceeds tolerance"))
    return t,0
end

function Zandmu_pcsaft_Prho(q::NamedTuple)
    _phase(q.phase)
    p,x = _native_input(q;lowlevel=true)
    P = _positive(q.P_Pa,"P_Pa")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    r = rho/sum(x .* p.mass)
    return _guard() do
        T,it = _temperature(P,r,x,p)
        s = _native_fields(_full(_prepare(T,x,p),r,p))
        merge(s,(iterations=it,pressure_residual_Pa=s.P_Pa-P,))
    end
end

pcsaft_Prho(q::NamedTuple) = Zandmu_pcsaft_Prho(q)

function display_compil_numpres(q::NamedTuple)
    return (converged=true,compiler_version=string("Julia ",VERSION),
            epsilon=eps(Float64),huge=floatmax(Float64),
            maxexponent=1024,minexponent=-1021,precision=15,
            gradual=nextfloat(0.0) < floatmin(Float64))
end

concapath(q::NamedTuple) =
    (converged=true,res=string(rstrip(q.sub1),"/",rstrip(q.sub2)))