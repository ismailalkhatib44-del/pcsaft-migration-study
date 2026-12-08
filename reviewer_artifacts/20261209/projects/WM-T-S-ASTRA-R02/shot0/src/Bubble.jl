function failed_bubble(message; residual=Inf)
    return (converged=false, message=message, P_Pa=NaN,
        y_vapor=fill(NaN,2), rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN, residual=residual)
end

function phase_chemical(T,P,x,p,ph)
    c = context(T,x,p)
    rr = density_roots(c,P)
    isempty(rr) && return nothing
    eta = ph == "liquid" ? last(rr) : first(rr)
    v = eos(c,eta)
    v.Z > 0 || return nothing
    ch = chemical(c,eta)
    all(isfinite,ch.lnphi) || return nothing
    return (lnphi=ch.lnphi,rho=eta/c.c,eta=eta)
end

function logistic(u)
    if u >= 0
        return 1 / (1+exp(-u))
    else
        e = exp(u)
        return e / (1+e)
    end
end

function bubble_residual(T,x,p,u)
    abs(u[2]) <= 32 && -25 <= u[1] <= 30 || return nothing
    P = exp(u[1])
    y1 = logistic(u[2])
    y = [y1,1-y1]
    l = phase_chemical(T,P,x,p,"liquid")
    v = phase_chemical(T,P,y,p,"vapor")
    (l === nothing || v === nothing) && return nothing
    # Reject the ubiquitous homogeneous/trivial solution.
    l.rho > v.rho*(1+1e-5) || return nothing
    f = log.(x) .+ l.lnphi .- log.(y) .- v.lnphi
    all(isfinite,f) || return nothing
    return (f=f,P=P,y=y,l=l,v=v)
end

# Pure saturation is also used to initialize binary calculations when available.
function pure_saturation(T,x,p)
    c = context(T,x,p)
    sp = spinodals(c)
    length(sp) >= 2 || return nothing
    pv = [pressure_eta(c,t) for t in sp]
    hi = maximum(pv)
    hi > 0 || return nothing
    lo = max(1e-8,minimum(pv))
    hi > lo || return nothing
    lo = max(lo*(1+1e-9),hi*1e-13)
    hi *= 1-1e-9
    hi > lo || return nothing
    function gf(logp)
        P = exp(logp)
        rr = density_roots(c,P)
        length(rr) >= 2 || return NaN
        l, v = eos(c,last(rr)), eos(c,first(rr))
        min(l.Z,v.Z) > 0 || return NaN
        return l.a+l.Z-log(l.Z) - (v.a+v.Z-log(v.Z))
    end
    previous = NaN
    previous_f = NaN
    for lp in range(log(lo),log(hi);length=100)
        f = gf(lp)
        if isfinite(f) && isfinite(previous_f) &&
           (signbit(f) != signbit(previous_f) || f == 0)
            root, ok = bisect(gf,previous,lp;xtol=1e-12,ftol=1e-11)
            if ok
                P = exp(root)
                rr = density_roots(c,P)
                length(rr) >= 2 || return nothing
                return (P=P,rl=last(rr)/c.c,rv=first(rr)/c.c)
            end
        end
        previous, previous_f = lp,f
    end
    return nothing
end

function bubble_core(T,x,p,M; initial=nothing)
    if x[1] == 0 || x[2] == 0
        s = pure_saturation(T,x,p)
        s === nothing && return failed_bubble("no resolved pure-component coexistence")
        return (converged=true,message="pure-component endpoint",P_Pa=s.P,
            y_vapor=copy(x),rho_liquid_mol_m3=s.rl,
            rho_vapor_mol_m3=s.rv,residual=0.0)
    end
    seeds = Tuple{Float64,Float64}[]
    initial !== nothing && push!(seeds,(Float64(initial[1]),Float64(initial[2])))
    s1 = pure_saturation(T,[1.0,0.0],p)
    s2 = pure_saturation(T,[0.0,1.0],p)
    if s1 !== nothing && s2 !== nothing
        P0 = x[1]*s1.P+x[2]*s2.P
        push!(seeds,(P0,clamp(x[1]*s1.P/P0,1e-8,1-1e-8)))
    end
    push!(seeds,(100.0,0.99999))
    scale = R*T*0.05/context(T,x,p).c
    for fac in (0.01,0.05,0.2,0.5,1.0,2.0)
        for y0 in (0.99,0.5,0.01,x[1])
            push!(seeds,(fac*scale,clamp(y0,1e-8,1-1e-8)))
        end
    end
    best = Inf
    for (P0,y0) in seeds
        P0 > 0 && 0 < y0 < 1 || continue
        u = [log(P0),log(y0/(1-y0))]
        for it in 1:70
            a = bubble_residual(T,x,p,u)
            a === nothing && break
            err = maximum(abs.(a.f))
            best = min(best,err)
            if err < 2e-9
                return (converged=true,message="ok",P_Pa=a.P,y_vapor=a.y,
                    rho_liquid_mol_m3=a.l.rho,rho_vapor_mol_m3=a.v.rho,
                    residual=err,iterations=it)
            end
            J = zeros(2,2)
            valid = true
            h = 1e-4
            for j in 1:2
                up, um = copy(u),copy(u)
                up[j] += h
                um[j] -= h
                ap = bubble_residual(T,x,p,up)
                am = bubble_residual(T,x,p,um)
                if ap !== nothing && am !== nothing
                    J[:,j] = (ap.f-am.f)/(2*h)
                elseif ap !== nothing
                    J[:,j] = (ap.f-a.f)/h
                elseif am !== nothing
                    J[:,j] = (a.f-am.f)/h
                else
                    valid = false
                    break
                end
            end
            valid || break
            det = J[1,1]*J[2,2]-J[1,2]*J[2,1]
            abs(det) > 1e-14 && isfinite(det) || break
            step = [(-a.f[1]*J[2,2]+a.f[2]*J[1,2])/det,
                    (-J[1,1]*a.f[2]+J[2,1]*a.f[1])/det]
            all(isfinite,step) || break
            step ./= max(1.0,maximum(abs.(step))/3)
            accepted = false
            factor = 1.0
            for ls in 1:22
                trial = u + factor*step
                b = bubble_residual(T,x,p,trial)
                if b !== nothing && maximum(abs.(b.f)) < err
                    u = trial
                    accepted = true
                    break
                end
                factor /= 2
            end
            accepted || break
        end
    end
    return failed_bubble("no distinct liquid-vapor solution converged";residual=best)
end

"""
Isothermal binary bubble point from equality of component fugacities.
Pure endpoints use a pure saturation calculation. No critical constants,
vapor-pressure correlations, or reference-state lookup values are used.
"""
function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = positive(T_K,"T_K")
    p = parameters(m,sigma_A,epsilon_K,kij)
    p.n == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    x = composition(x_liquid,2)
    M = masses(molar_mass_g_mol,2)
    return bubble_core(T,x,p,M)
end