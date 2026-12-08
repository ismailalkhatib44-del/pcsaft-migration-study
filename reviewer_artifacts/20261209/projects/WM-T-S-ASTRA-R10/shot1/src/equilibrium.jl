function bubble_failure(msg)
    (;converged=false,message=String(msg),P_Pa=NaN,
      y_vapor=fill(NaN,2),rho_liquid_mol_m3=NaN,
      rho_vapor_mol_m3=NaN,iterations=0,fugacity_residual=Inf)
end

# Pure saturation uses equality of residual Gibbs energies between distinct,
# mechanically stable roots. No vapor-pressure correlation is introduced.
function pure_saturation(T,p,c)
    b = prepare(T,[1.0],p,zeros(1,1),c)
    ex = extrema(b,c)
    length(ex) >= 2 || throw(CalculationFailure("no subcritical pure isotherm"))
    vals = [pressure_eta(e,b,c) for e in ex]
    hi = maximum(vals)
    hi > 0 || throw(CalculationFailure("no positive saturation pressure window"))
    lo = max(minimum(vals),hi*1e-12)
    lo < hi || throw(CalculationFailure("empty saturation interval"))
    lo += (hi-lo)*1e-10
    hi -= (hi-lo)*1e-10
    function difference(P)
        ns = density_roots(P,b,c,ex)
        length(ns) >= 2 || return NaN
        v,l = kernel(ns[1],b,c),kernel(ns[end],b,c)
        l.a+l.Z-1-log(l.Z)-(v.a+v.Z-1-log(v.Z))
    end
    grid = sort!(unique(vcat(exp.(range(log(lo),log(hi),length=90)),
                              collect(range(lo,hi,length=60)))))
    P0 = grid[1]
    f0 = difference(P0)
    for P1 in grid[2:end]
        f1 = difference(P1)
        if isfinite(f0) && isfinite(f1) &&
           (f0 == 0 || f1 == 0 || signbit(f0) != signbit(f1))
            P = f0 == 0 ? P0 : (f1 == 0 ? P1 : bisect(difference,P0,P1))
            ns = density_roots(P,b,c,ex)
            ns[end]/ns[1] > 1.0001 ||
                throw(CalculationFailure("coincident saturation phases"))
            return (P=P,nL=ns[end],nV=ns[1])
        end
        P0,f0 = P1,f1
    end
    throw(CalculationFailure("pure coexistence Gibbs residual not bracketed"))
end

logistic(v) = v >= 0 ? inv(1+exp(-v)) : exp(v)/(1+exp(v))
logit(v) = log(v)-log1p(-v)

function bubble_internal(T,x,p,K,c; seed=nothing)
    length(x) == 2 || throw(ArgumentError("bubble point requires two components"))
    if x[1] == 0 || x[2] == 0
        i = x[1] == 0 ? 2 : 1
        pp = Parameters([p.m[i]],[p.sigma[i]],[p.energy[i]],[p.mass[i]])
        try
            r = pure_saturation(T,pp,c)
            return (converged=true,message="pure-component endpoint",P_Pa=r.P,
                    y_vapor=copy(x),rho_liquid_mol_m3=r.nL,
                    rho_vapor_mol_m3=r.nV,iterations=0,fugacity_residual=0.0)
        catch e
            e isa CalculationFailure || rethrow()
            return bubble_failure(e.message)
        end
    end
    bl = prepare(T,x,p,K,c)
    el = extrema(bl,c)
    function residual(u)
        P = exp(u[1])
        isfinite(P) && P > 0 || throw(CalculationFailure("bubble pressure overflow"))
        y1 = logistic(u[2])
        0 < y1 < 1 || throw(CalculationFailure("bubble composition at numerical boundary"))
        y = [y1,1-y1]
        bv = prepare(T,y,p,K,c)
        nL = phase_density(P,bl,c,"liquid",el)
        nV = phase_density(P,bv,c,"vapor")
        nL > 1.0001*nV || throw(CalculationFailure("bubble phases not distinct"))
        l,v = chemical(nL,bl,c),chemical(nV,bv,c)
        F = log.(x) .+ l.lnphi .- log.(y) .- v.lnphi
        all(isfinite,F) || throw(CalculationFailure("nonfinite bubble fugacity"))
        (;F,P,y,nL,nV)
    end
    function trial(u)
        try
            residual(u)
        catch e
            e isa CalculationFailure || rethrow()
            nothing
        end
    end

    seeds = Vector{Vector{Float64}}()
    if seed !== nothing
        Ps,ys = seed
        if isfinite(Ps) && Ps > 0 && 0 < ys < 1
            push!(seeds,[log(Ps),logit(ys)])
        end
    end
    # Pure saturation is only an initialization; the final solution always
    # satisfies both mixture fugacity equations.
    ps = fill(NaN,2)
    for i in 1:2
        pp = Parameters([p.m[i]],[p.sigma[i]],[p.energy[i]],[p.mass[i]])
        try
            ps[i] = pure_saturation(T,pp,c).P
        catch e
            e isa CalculationFailure || rethrow()
        end
    end
    if all(isfinite,ps)
        P0 = sum(x .* ps)
        y0 = clamp(x[1]*ps[1]/P0,1e-8,1-1e-8)
        push!(seeds,[log(P0),logit(y0)])
    end
    scale = c.Rp*T/bl.factor
    for factor in (0.001,0.01,0.03,0.1,0.0001,0.3)
        for y in (0.9,0.1,0.5,0.99,0.01)
            push!(seeds,[log(scale*factor),logit(y)])
        end
    end
    push!(seeds,[log(100.0),logit(0.99999)])

    total_iterations = 0
    best = Inf
    for start in seeds
        u = copy(start)
        r = trial(u)
        r === nothing && continue
        for it in 1:75
            total_iterations += 1
            err = maximum(abs.(r.F))
            best = min(best,err)
            if err < 2e-8
                return (converged=true,message="distinct phases; fugacities matched",
                        P_Pa=r.P,y_vapor=r.y,rho_liquid_mol_m3=r.nL,
                        rho_vapor_mol_m3=r.nV,iterations=total_iterations,
                        fugacity_residual=err)
            end
            J = zeros(2,2)
            usable = true
            h = 1e-4
            for j in 1:2
                up,um = copy(u),copy(u)
                up[j] += h
                um[j] -= h
                rp,rm = trial(up),trial(um)
                if rp !== nothing && rm !== nothing
                    J[:,j] = (rp.F .- rm.F)./(2h)
                elseif rp !== nothing
                    J[:,j] = (rp.F .- r.F)./h
                elseif rm !== nothing
                    J[:,j] = (r.F .- rm.F)./h
                else
                    usable = false
                    break
                end
            end
            usable || break
            sol = resol_sys2x2((A=J,B=-r.F))
            sol.converged || break
            step = sol.X
            # Limits are on numerical coordinates, not thermodynamic parameters.
            step ./= max(1.0,maximum(abs.(step))/3)
            accepted = false
            lambda = 1.0
            for ls in 1:24
                unew = u .+ lambda.*step
                rn = trial(unew)
                if rn !== nothing && maximum(abs.(rn.F)) < err
                    u,r = unew,rn
                    accepted = true
                    break
                end
                lambda /= 2
            end
            accepted || break
        end
    end
    merge(bubble_failure("bubble iteration failed; best log-fugacity residual=$best"),
          (iterations=total_iterations,fugacity_residual=best,))
end

function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = positive(T_K,"T_K")
    p = parameters(m,sigma_A,epsilon_K,molar_mass_g_mol)
    length(m) == 2 || throw(ArgumentError("binary bubble interface requires length two"))
    x = composition(x_liquid,2)
    K = interaction(kij,2)
    bubble_internal(T,x,p,K,SI)
end

# Callable migration of the source continuation experiment. It returns arrays
# rather than opening fixed filenames. The example script writes the old files.
function binary_N2CH4_demo(q::NamedTuple)
    T = positive(get(q,:T_K,110.0),"T_K")
    names = get(q,:species,["N2","CH4"])
    length(names) == 2 || throw(ArgumentError("binary species required"))
    count = get(q,:N_N2,3000)
    count isa Integer && count >= 2 || throw(ArgumentError("N_N2 must be integer >= 2"))
    lower = Float64(get(q,:x_N2_1,0.0001))
    upper = Float64(get(q,:x_N2_2,0.999))
    0 < lower < upper < 1 || throw(ArgumentError("composition scan bounds"))
    b = native_model(merge(q,(species=names,x=[lower,1-lower])),T)
    xx,yy,pp = Float64[],Float64[],Float64[]
    states = NamedTuple[]
    seed = (get(q,:P_Pa,100.0),get(q,:y1_initial,0.99999))
    for i in 0:count-2
        xi = lower+i*(upper-lower)/(count-1)
        r = bubble_internal(T,[xi,1-xi],b.p,b.K,LEGACY;seed=seed)
        push!(states,r)
        if !r.converged
            return (converged=false,x=xx,y=yy,P=pp,states=states,
                    failed_x=xi,message=r.message)
        end
        push!(xx,xi)
        push!(yy,r.y_vapor[1])
        push!(pp,r.P_Pa)
        seed = (r.P_Pa,r.y_vapor[1])
    end
    (;converged=true,x=xx,y=yy,P=pp,states,message="ok")
end