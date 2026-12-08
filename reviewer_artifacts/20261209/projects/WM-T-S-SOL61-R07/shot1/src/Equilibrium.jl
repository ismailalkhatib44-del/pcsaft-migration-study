function bubble_failure(message)
    (P_Pa=NaN, y_vapor=fill(NaN,2), rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN, converged=false, message=message,
     iterations=0, fugacity_log_residual=fill(NaN,2))
end

# A vapor Newton solve accelerates bubble iterations. If it loses its dilute
# branch, a full root enumeration supplies the lowest stable density.
function vapor_density(T,P,x,model)
    scale = eta_scale(T,x,model)
    e = min(P/(R*T*scale),0.05)
    e = max(e,1e-14)
    for it in 1:35
        p = pressure_raw(T,e*scale,x,model).P_Pa
        if abs(p-P) < max(1e-7,2e-10*P)
            return e*scale
        end
        h = min(max(e*1e-5,1e-12),e/2,(ETAMAX-e)/2)
        dp = (pressure_raw(T,(e+h)*scale,x,model).P_Pa-
              pressure_raw(T,(e-h)*scale,x,model).P_Pa)/(2h)
        isfinite(dp) && dp > 0 || break
        en = e-(p-P)/dp
        if !(0 < en < min(0.3,ETAMAX))
            break
        end
        e = en
    end
    rr = density_roots(isotherm(T,x,model),P)
    isempty(rr) ? NaN : first(rr)
end

function bubble_residual(T,x,model,isoL,u,v)
    isfinite(u) && isfinite(v) && -35 < u < 35 || return nothing
    P = exp(u)
    y1 = v >= 0 ? 1/(1+exp(-v)) : exp(v)/(1+exp(v))
    0 < y1 < 1 || return nothing
    y = [y1,1-y1]
    rr = density_roots(isoL,P)
    isempty(rr) && return nothing
    rl = last(rr)
    rv = vapor_density(T,P,y,model)
    isfinite(rv) && rl > rv*(1+1e-6) || return nothing
    l = properties(T,rl,x,model)
    vap = properties(T,rv,y,model)
    l.converged && vap.converged || return nothing
    F = log.(x)+l.lnphi-log.(y)-vap.lnphi
    all(isfinite,F) || return nothing
    (F=F, P=P, y=y, rl=rl, rv=rv)
end

function pure_saturation(T,x,model,iso)
    # At an endpoint use equality of the present component's fugacities.
    k = argmax(x)
    base = R*T*iso.scale
    pp = exp.(collect(range(log(max(1e-8,base*1e-12)),
                            log(base*2),length=220)))
    previous = nothing
    function residual(P)
        rr = density_roots(iso,P)
        length(rr) >= 2 || return nothing
        l = properties(T,last(rr),x,model)
        v = properties(T,first(rr),x,model)
        l.converged && v.converged || return nothing
        (f=l.lnphi[k]-v.lnphi[k], rl=last(rr), rv=first(rr))
    end
    for P in pp
        r = residual(P)
        if r === nothing
            previous = nothing
            continue
        end
        if abs(r.f) < 1e-9
            return (P_Pa=P,y_vapor=copy(x),rho_liquid_mol_m3=r.rl,
                    rho_vapor_mol_m3=r.rv,converged=true,message="ok",
                    iterations=0,fugacity_log_residual=[r.f])
        end
        if previous !== nothing && signbit(previous.r.f) != signbit(r.f)
            lo,hi = previous.P,P
            fl = previous.r.f
            for it in 1:80
                mid = sqrt(lo*hi)
                rm = residual(mid)
                rm === nothing && return bubble_failure("lost saturation branches")
                if abs(rm.f) < 1e-9
                    return (P_Pa=mid,y_vapor=copy(x),rho_liquid_mol_m3=rm.rl,
                            rho_vapor_mol_m3=rm.rv,converged=true,message="ok",
                            iterations=it,fugacity_log_residual=[rm.f])
                end
                if signbit(rm.f) == signbit(fl)
                    lo,fl = mid,rm.f
                else
                    hi = mid
                end
            end
            return bubble_failure("pure saturation iteration limit")
        end
        previous = (P=P,r=r)
    end
    bubble_failure("no distinct pure saturation branches or sign bracket found")
end

function bubble_raw(T,x,model; P_guess=nothing, y_guess=nothing)
    length(x) == 2 || throw(ArgumentError("binary bubble_point requires two components"))
    isoL = isotherm(T,x,model)
    any(t -> t == 0,x) && return pure_saturation(T,x,model,isoL)
    logweights = [log(x[i])-model.m[i]*model.epsilon[i]/T for i in 1:2]
    weights = exp.(logweights .- maximum(logweights))
    yy = weights/sum(weights)
    base = max(1e-6,R*T*isoL.scale*0.005)
    seeds = Tuple{Float64,Float64}[]
    if P_guess !== nothing
        pg = positive(P_guess,"P_guess_Pa")
        yg = y_guess === nothing ? yy[1] : Float64(y_guess[1])
        0 < yg < 1 || throw(ArgumentError("initial vapor composition must be interior"))
        push!(seeds,(pg,yg))
    end
    for factor in (1.0,0.01,0.1,1e-4,10.0,1e-6)
        push!(seeds,(base*factor,clamp(yy[1],1e-10,1-1e-10)))
    end
    for (pg,yg) in seeds
        u,v = log(pg),log(yg/(1-yg))
        for it in 1:80
            r = bubble_residual(T,x,model,isoL,u,v)
            r === nothing && break
            if maximum(abs.(r.F)) < 1e-8
                return (P_Pa=r.P,y_vapor=r.y,rho_liquid_mol_m3=r.rl,
                        rho_vapor_mol_m3=r.rv,converged=true,message="ok",
                        iterations=it,fugacity_log_residual=r.F)
            end
            h = 1e-4
            ru = bubble_residual(T,x,model,isoL,u+h,v)
            rv = bubble_residual(T,x,model,isoL,u,v+h)
            ru === nothing && break
            rv === nothing && break
            j11,j21 = (ru.F-r.F)/h
            j12,j22 = (rv.F-r.F)/h
            det = j11*j22-j21*j12
            isfinite(det) && abs(det) > 1e-14 || break
            du = (-r.F[1]*j22+r.F[2]*j12)/det
            dv = (-j11*r.F[2]+j21*r.F[1])/det
            scale = max(1.0,abs(du)/2,abs(dv)/3)
            du,dv = du/scale,dv/scale
            accepted = false
            for ls in 0:12
                factor = 0.5^ls
                rn = bubble_residual(T,x,model,isoL,u+factor*du,v+factor*dv)
                if rn !== nothing && maximum(abs.(rn.F)) < maximum(abs.(r.F))
                    u,v = u+factor*du,v+factor*dv
                    accepted = true
                    break
                end
            end
            accepted || break
        end
    end
    bubble_failure("bubble solver failed; no certified distinct-phase equilibrium")
end

function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = positive(T_K,"T_K")
    length(m) == 2 || throw(ArgumentError("binary bubble_point requires two components"))
    model = _model(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    x = composition(x_liquid,2)
    bubble_raw(T,x,model)
end

function bubble_point(q::NamedTuple)
    names,x,model = named_inputs(q)
    T = positive(q.T_K,"T_K")
    r = bubble_raw(T,x,model;
        P_guess=getq(q,:P_guess_Pa,nothing),y_guess=getq(q,:y_guess,nothing))
    merge(r,(P=r.P_Pa,y=r.y_vapor))
end

function binary_N2CH4_demo(q::NamedTuple)
    T = positive(getq(q,:T_K,110.0),"T_K")
    species = getq(q,:species,["N2","CH4"])
    npoints = Int(getq(q,:N_points,3000))
    npoints >= 2 || throw(ArgumentError("N_points must be at least two"))
    xmin,xmax = getq(q,:x_min,0.0001),getq(q,:x_max,0.999)
    0 < xmin < xmax < 1 || throw(ArgumentError("curve limits must be interior and ordered"))
    query = merge(q,(species=species,x=[Float64(xmin),1-Float64(xmin)]))
    _,_,model = named_inputs(query)
    length(species) == 2 || throw(ArgumentError("binary curve needs two species"))
    xs,ys,ps = Float64[],Float64[],Float64[]
    pg = getq(q,:P_guess_Pa,100.0)
    yg = getq(q,:y_guess,[0.99999,0.00001])
    # Source writes N_points-1 rows, excluding the final grid point.
    grid = collect(range(Float64(xmin),Float64(xmax),length=npoints))[1:end-1]
    for xx in grid
        result = bubble_raw(T,[xx,1-xx],model; P_guess=pg,y_guess=yg)
        if !result.converged
            return (xN2=xs,yN2=ys,P_bar=ps,T=T,converged=false,
                    failed_x=xx,message=result.message)
        end
        push!(xs,xx)
        push!(ys,result.y_vapor[1])
        push!(ps,result.P_Pa/onebar_in_Pa)
        pg,yg = result.P_Pa,result.y_vapor
    end
    (xN2=xs,yN2=ys,P_bar=ps,T=T,converged=true,message="ok")
end