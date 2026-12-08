# Equilibrium is imposed in terms of molecular-density chemical potentials.
# u[1] = log(rho_L); u[i+1] = log(rho_V*y_i/x_i).
# The latter also gives an infinite-dilution variable when x_i is zero.
function _vle_residual(model, T, x, cl, u)
    all(isfinite,u) || return nothing
    any(t -> abs(t) > 650, u) && return nothing
    rl = exp(u[1])
    el = rl*cl.volume
    0 < el < ETA_MAX || return nothing
    v1 = x[1]*exp(u[2])
    v2 = x[2]*exp(u[3])
    rv = v1+v2
    isfinite(rv) && rv > 0 || return nothing
    y = [v1/rv,v2/rv]
    cv = _prepare(model,T,y)
    ev = rv*cv.volume
    0 < ev < ETA_MAX || return nothing
    zl = _parts(cl,el)
    zv = _parts(cv,ev)
    ml = _chemical(model,T,x,rl,zl)
    mv = _chemical(model,T,y,rv,zv)
    F = [zl.Z - rv/rl*zv.Z,
         u[2]-u[1]+mv[1]-ml[1],
         u[3]-u[1]+mv[2]-ml[2]]
    all(isfinite,F) || return nothing
    return (; F, rl, rv, y, el, ev, zl, zv, cv, ml, mv)
end

function _vle_jacobian(model,T,x,cl,u)
    h = 1.0e-5
    J = zeros(3,3)
    for k in 1:3
        up,um = copy(u),copy(u)
        up[k] += h
        um[k] -= h
        p = _vle_residual(model,T,x,cl,up)
        m = _vle_residual(model,T,x,cl,um)
        (p === nothing || m === nothing) && return nothing
        J[:,k] .= (p.F .- m.F) ./ (2*h)
    end
    return J
end

function _vle_trial(model,T,x,cl,u0,lower)
    u = copy(u0)
    for it in 1:80
        w = _vle_residual(model,T,x,cl,u)
        w === nothing && return nothing
        residual = maximum(abs,w.F)
        if residual < 3e-11
            w.rv < w.rl*(1-1e-5) || return nothing
            w.zv.Z > 0 && w.zl.Z > 0 || return nothing
            _slope(cl,w.el) > 0 && _slope(w.cv,w.ev) > 0 || return nothing
            w.el >= lower-1e-9 || return nothing
            # A high-density root cannot be used as the vapor.
            vb = _branches(w.cv)
            w.ev <= first(vb)[2]+1e-8 || return nothing
            P = model.rp*T*w.rv*w.zv.Z
            P > 0 && isfinite(P) || return nothing
            # Polish the liquid pressure without differencing two large
            # chemical potentials. The vapor pressure is well conditioned.
            br = last(_branches(cl))
            t = _invert_branch(cl,P*cl.volume/(model.rp*T),br[1],br[2])
            t === nothing && return nothing
            rl = t/cl.volume
            rl > w.rv*(1+1e-5) || return nothing
            l = _parts(cl,t)
            ml = _chemical(model,T,x,rl,l)
            errors = Float64[]
            for i in 1:2
                if x[i] > 0
                    w.y[i] > 0 || return nothing
                    push!(errors,log(w.rv*w.y[i]/(rl*x[i])) + w.mv[i]-ml[i])
                end
            end
            maximum(abs,errors) < 2.0e-7 || return nothing
            return (converged=true,P_Pa=P,y_vapor=w.y,
                    rho_liquid_mol_m3=rl,rho_vapor_mol_m3=w.rv,
                    rho_liquid_kg_m3=rl*_mass(model,x),
                    rho_vapor_kg_m3=w.rv*_mass(model,w.y),
                    iterations=it, equilibrium_residual=maximum(abs,errors),
                    log_variables=[log(rl),u[2],u[3]])
        end
        J = _vle_jacobian(model,T,x,cl,u)
        J === nothing && return nothing
        du = try
            -(J \ w.F)
        catch err
            err isa SingularException || rethrow()
            return nothing
        end
        all(isfinite,du) || return nothing
        scale = max(1.0,maximum(abs,du)/3.0)
        du ./= scale
        # Keep iterates on the high-density side of the liquid spinodal.
        accepted = false
        lambda = 1.0
        cost = sum(abs2,w.F)
        for j in 1:32
            un = u .+ lambda .* du
            wn = _vle_residual(model,T,x,cl,un)
            if wn !== nothing && wn.el > lower &&
               wn.rv < wn.rl*(1-1e-7) &&
               sum(abs2,wn.F) < cost*(1-1e-4*lambda)
                u = un
                accepted = true
                break
            end
            lambda *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble(model,T,x; previous=nothing)
    cl = _prepare(model,T,x)
    branches = _branches(cl)
    lo,hi = last(branches)
    if count(t -> t > 0, x) == 1 && length(branches) < 2
        _fail("no subcritical coexistence loop for the pure endpoint")
    end
    if previous !== nothing
        result = _vle_trial(model,T,x,cl,previous,lo)
        result !== nothing && return result
    end
    starts = Float64[]
    if lo > 0
        if _peta(cl,lo) <= 0
            zeroP = _invert_branch(cl,0.0,lo,hi)
            if zeroP !== nothing
                push!(starts,min(zeroP+1e-5,hi-1e-5))
            end
        else
            push!(starts,lo+0.035*(hi-lo))
        end
        push!(starts,lo+0.10*(hi-lo))
        push!(starts,lo+0.22*(hi-lo))
    else
        append!(starts,[0.32,0.22,0.42,0.15])
    end
    for el in starts
        0 < el < ETA_MAX || continue
        rl = el/cl.volume
        zl = _parts(cl,el)
        ml = _chemical(model,T,x,rl,zl)
        all(isfinite,ml) || continue
        # Ideal-vapor first estimate, followed by different density scales
        # if the Newton basin is narrow.
        logl = log(rl)
        logs = clamp.(ml,-600.0,50.0)
        r = x[1]*exp(logs[1]) + x[2]*exp(logs[2])
        r > 0 && isfinite(r) || continue
        shift = min(0.0,log(0.55/r))
        for factor in (1.0,0.4,1.8,0.12)
            add = shift + log(factor)
            u = [logl, logl+logs[1]+add, logl+logs[2]+add]
            result = _vle_trial(model,T,x,cl,u,lo)
            result !== nothing && return result
        end
    end
    _fail("no distinct mechanically stable binary bubble point converged")
end

function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = _positive(T_K,"T_K")
    model = _model(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    _require(length(model.m) == 2,"bubble_point requires two components")
    x = _composition(x_liquid,2)
    return _attempt() do
        _bubble(model,T,x)
    end
end