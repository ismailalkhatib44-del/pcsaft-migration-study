function _native_fields(w)
    return merge(w,(rho=w.rho_kg_m3,rho_MKSA=w.rho_kg_m3,
                    T=w.T_K,P=w.P_Pa,Psaft=w.P_Pa,
                    ares=w.Ares_J_mol,a_res=w.Ares_J_mol,
                    ln_phi=w.lnphi))
end

function P_pcsaft_rho(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    mix = _mixture(q;explicit_k=true)
    model = _native_model(mix,T)
    return _attempt() do
        w = _thermo(model,T,mix.x,rho/_mass(model,mix.x);caloric=false)
        _native_fields(w)
    end
end

function P_pcsaft_eta(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    eta = _positive(q.eta,"eta")
    _check_eta(eta)
    mix = _mixture(q;explicit_k=true)
    model = _native_model(mix,T)
    return _attempt() do
        c = _prepare(model,T,mix.x)
        rho = eta/c.volume
        w = _thermo(model,T,mix.x,rho;caloric=false)
        _native_fields(w)
    end
end

function pcsaft_rhoT(q::NamedTuple)
    _phase(q.phase;stable=false)
    T = _positive(q.T_K,"T_K")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    mix = _mixture(q)
    model = _native_model(mix,T)
    return _attempt() do
        w = _native_fields(_thermo(model,T,mix.x,rho/_mass(model,mix.x)))
        if w.Z <= 0
            return merge(w,(converged=false,message="pressure calculated but ln_phi_k requires Z > 0"))
        end
        w
    end
end

function Zandmu_pcsaft_PT(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    ph = _phase(q.phase;stable=false)
    mix = _mixture(q;explicit_k=true)
    return _attempt() do
        _native_fields(_native_state(mix,T,P,ph;caloric=true))
    end
end

function pcsaft_PT(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    ph = _phase(q.phase;stable=false)
    mix = _mixture(q)
    model = _native_model(mix,T)
    return _attempt() do
        w = _native_fields(_native_state(mix,T,P,ph;caloric=true))
        # Recreate the optional Fortran diagnostic exactly in its original
        # derivative convention. The A.46 enthalpy is supplied separately.
        t1,t2 = T*(1-1e-4),T*(1+1e-4)
        l = _native_state(mix,t1,P,ph;fixed_model=model)
        h = _native_state(mix,t2,P,ph;fixed_model=model)
        legacy = -(h.Ares_J_mol-l.Ares_J_mol)/(t2-t1)/R_gas + w.Z-1
        isfinite(legacy) || _fail("nonfinite source enthalpy diagnostic")
        merge(w,(hressRT=legacy,hressRT_A46=w.Hres_over_RT))
    end
end

# Pressure-temperature inversion at constant mass density.
# Interaction parameters are evaluated at every trial temperature.
function _temperature_root(mix,P,rho)
    function residual(T)
        model = _native_model(mix,T)
        r = rho/_mass(model,mix.x)
        c = _prepare(model,T,mix.x)
        eta = r*c.volume
        if !(0 < eta <= ETA_MAX)
            return NaN
        end
        return r*model.rp*T*_parts(c,eta).Z-P
    end

    # Start with the original 273 K guess, using a properly scaled Newton step.
    t = 273.0
    for it in 1:35
        f = residual(t)
        isfinite(f) || break
        abs(f) <= max(1e-9*P,1e-6) && return (t,it)
        h = 1e-5*t
        d = (residual(t+h)-residual(t-h))/(2*h)
        isfinite(d) && d != 0 || break
        step = clamp(-f/d,-0.8*t,3*t)
        accepted = false
        for j in 1:20
            tn = t+step
            fn = residual(tn)
            if tn > 0 && isfinite(fn) && abs(fn) < abs(f)
                t = tn
                accepted = true
                break
            end
            step *= 0.5
        end
        accepted || break
    end

    # Geometric bracketing provides a fallback for poor Newton guesses.
    model = _native_model(mix,273.0)
    ideal = P*_mass(model,mix.x)/(rho*model.rp)
    upper = max(1e5,10*ideal,20*maximum(mix.epsilon))
    isfinite(upper) || _fail("temperature bracket overflow")
    grid = exp.(range(log(1e-3),log(upper);length=360))
    last_t = NaN
    last_f = NaN
    roots = Float64[]
    for ti in grid
        fi = residual(ti)
        if isfinite(fi)
            if fi == 0
                push!(roots,ti)
            elseif isfinite(last_f) && signbit(fi) != signbit(last_f)
                push!(roots,_bisect_zero(residual,last_t,ti))
            end
            last_t,last_f = ti,fi
        else
            last_f = NaN
        end
    end
    isempty(roots) && _fail("no positive temperature root found")
    return (roots[argmin(abs.(roots .- 273.0))],length(grid))
end

function _prho(q,explicit_k)
    _phase(q.phase;stable=false)
    P = _positive(q.P_Pa,"P_Pa")
    rho = _positive(q.rho_kg_m3,"rho_kg_m3")
    mix = _mixture(q;explicit_k=explicit_k)
    return _attempt() do
        T,iterations = _temperature_root(mix,P,rho)
        model = _native_model(mix,T)
        w = _native_fields(_thermo(model,T,mix.x,rho/_mass(model,mix.x)))
        abs(w.P-P) <= max(2e-8*P,2e-5) || _fail("temperature root residual too large")
        w.Z > 0 || _fail("nonpositive compressibility at temperature root")
        merge(w,(iterations=iterations,pressure_residual_Pa=w.P-P))
    end
end

pcsaft_Prho(q::NamedTuple) = _prho(q,false)
Zandmu_pcsaft_Prho(q::NamedTuple) = _prho(q,true)

function resol_sys2x2(q::NamedTuple)
    _require(q.A isa AbstractMatrix && size(q.A) == (2,2),"A must be 2 by 2")
    A = Matrix{Float64}(q.A)
    B = _vec(q.B,"B")
    _require(length(B) == 2 && all(isfinite,A),"invalid 2 by 2 system")
    det = A[1,1]*A[2,2] - A[2,1]*A[1,2]
    if det == 0 || !isfinite(det)
        return (converged=false,message="singular 2 by 2 system")
    end
    X = [(B[1]*A[2,2]-B[2]*A[1,2])/det,
         (A[1,1]*B[2]-A[2,1]*B[1])/det]
    all(isfinite,X) || return (converged=false,message="nonfinite linear solution")
    return (converged=true,X=X,det=det)
end