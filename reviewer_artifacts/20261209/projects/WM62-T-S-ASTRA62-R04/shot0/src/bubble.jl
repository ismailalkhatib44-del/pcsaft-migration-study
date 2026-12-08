# Binary equilibrium in natural logarithms of the two molar densities
# and the change of log composition odds. Eliminating pressure avoids
# evaluating log(Z) at intermediate negative-pressure iterates.

function _vapor_composition(x,u)
    if x[1] == 0
        return [0.0,1.0],0.0
    elseif x[2] == 0
        return [1.0,0.0],u
    end
    a = log(x[1])+u
    b = log(x[2])
    c = max(a,b)
    p,q = exp(a-c),exp(b-c)
    return [p/(p+q),q/(p+q)],c+log(p+q)
end

function _bubble_residual(f,T,x,sl,w)
    l,v,u = w
    if !all(isfinite,w) || l <= v+1e-8 || abs(l)>700 || abs(v)>700
        return nothing
    end
    rl,rv = exp(l),exp(v)
    y,lognorm = _vapor_composition(x,u)
    sv = _prepare(f,T,y)
    el,ev = sl.c*rl,sv.c*rv
    if !(0 < el < ETA_MAX && 0 < ev < ETA_MAX)
        return nothing
    end
    zl,zv = _Z(sl,el),_Z(sv,ev)
    al,av = _helm(sl,el),_helm(sv,ev)
    ml = _chemical(f,T,x,rl,sl,zl,al)
    mv = _chemical(f,T,y,rv,sv,zv,av)
    d1,d2 = ml[1]-mv[1],ml[2]-mv[2]
    # Equal pressures; weighted chemical-potential equality;
    # difference of the two chemical-potential equalities.
    r = [zl-exp(v-l)*zv,
         l-v+x[1]*d1+x[2]*d2-x[1]*u+lognorm,
         d1-d2-u]
    all(isfinite,r) || return nothing
    return (r=r,y=y,rl=rl,rv=rv,zl=zl,zv=zv,el=el,ev=ev,
            sv=sv,ml=ml,mv=mv)
end

_bubble_merit(a,w) = maximum(abs,a.r)/min(1.0,w[1]-w[2])

function _bubble_newton(f,T,x,sl,seed)
    w = copy(seed)
    for it in 1:100
        a = _bubble_residual(f,T,x,sl,w)
        isnothing(a) && return nothing
        merit = _bubble_merit(a,w)
        if merit < 2e-10
            # Discard the algebraically trivial single-phase solution.
            if w[1]-w[2] < 1e-5 || a.zv <= 0 ||
               _slope(sl,a.el) <= 0 || _slope(a.sv,a.ev) <= 0
                return nothing
            end
            P = f.rp*T*a.rv*a.zv
            isfinite(P) && P > 0 || return nothing
            # Liquid Z from the shared pressure avoids cancellation at
            # tiny vapor pressures. Check its consistency with the EOS.
            zlc = P/(f.rp*T*a.rl)
            tol = max(2e-8*zlc,2e-13*max(1.0,abs(_slope(sl,a.el))))
            if abs(a.zl-zlc) <= tol
                return (converged=true,P_Pa=P,y_vapor=a.y,
                        rho_liquid_mol_m3=a.rl,rho_vapor_mol_m3=a.rv,
                        rho_liquid_kg_m3=a.rl*sum(x .* f.mass),
                        rho_vapor_kg_m3=a.rv*sum(a.y .* f.mass),
                        lnphi_liquid=a.ml .- log(zlc),
                        lnphi_vapor=a.mv .- log(a.zv),
                        iterations=it,residual=merit,seed=copy(w))
            end
        end
        J = zeros(3,3)
        for j in 1:3
            h = 1e-5
            if j <= 2
                h = min(h,0.2*(w[1]-w[2]))
            end
            wp,wm = copy(w),copy(w)
            wp[j] += h
            wm[j] -= h
            ap = _bubble_residual(f,T,x,sl,wp)
            am = _bubble_residual(f,T,x,sl,wm)
            if !isnothing(ap) && !isnothing(am)
                J[:,j] .= (ap.r .- am.r) ./ (2*h)
            elseif !isnothing(ap)
                J[:,j] .= (ap.r .- a.r) ./ h
            elseif !isnothing(am)
                J[:,j] .= (a.r .- am.r) ./ h
            else
                return nothing
            end
        end
        all(isfinite,J) || return nothing
        delta = try
            J \ (-a.r)
        catch err
            err isa SingularException || rethrow()
            return nothing
        end
        all(isfinite,delta) || return nothing
        scale = max(1.0,abs(delta[1])/0.5,abs(delta[2])/3,abs(delta[3])/5)
        delta ./= scale
        accepted = false
        factor = 1.0
        for trial in 1:25
            wt = w .+ factor .* delta
            at = _bubble_residual(f,T,x,sl,wt)
            if !isnothing(at) && _bubble_merit(at,wt) < merit
                w = wt
                accepted = true
                break
            end
            factor *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble(f,T,x; previous=nothing)
    _require(length(x)==2,"bubble point requires exactly two components")
    sl = _prepare(f,T,x)
    if !isnothing(previous)
        result = _bubble_newton(f,T,x,sl,previous)
        !isnothing(result) && return result
    end
    turns = _turns(sl)
    guesses = Float64[]
    if length(turns) >= 2
        em = turns[end]
        if _red(sl,em) < 0 && _red(sl,ETA_MAX) > 0
            ez = _bisect(e -> _red(sl,e),em,ETA_MAX)
            push!(guesses,ez)
            push!(guesses,min(ez+0.025,ETA_MAX*0.99))
        else
            push!(guesses,min(em+0.04,ETA_MAX*0.99))
            push!(guesses,min(em+0.35*(em-turns[end-1]),ETA_MAX*0.99))
        end
    end
    append!(guesses,[0.42,0.32,0.23,0.16,0.50])
    for el in guesses
        0 < el < ETA_MAX || continue
        rl = el/sl.c
        l = log(rl)
        zl,al = _Z(sl,el),_helm(sl,el)
        ml = _chemical(f,T,x,rl,sl,zl,al)
        all(isfinite,ml) || continue
        u = ml[1]-ml[2]
        y,normlog = _vapor_composition(x,u)
        sv = _prepare(f,T,y)
        # Dilute vapor estimate from equality of the two chemical
        # potentials. Its cap is a starting value only.
        v0 = min(l+ml[2]+normlog,log(0.075/sv.c),l-0.5)
        vs = _turns(sv)
        if !isempty(vs)
            v0 = min(v0,log(0.85*vs[1]/sv.c))
        end
        for v in (v0,min(l-0.35,log(0.10/sv.c)),
                  min(l-1.5,log(0.025/sv.c)))
            v > -700 || continue
            result = _bubble_newton(f,T,x,sl,[l,v,u])
            !isnothing(result) && return result
        end
    end
    throw(SolveFailure("could not locate distinct liquid and vapor roots satisfying binary equilibrium"))
end

"""
    bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)

Solve the isothermal binary bubble-point problem from equality of
pressure and component fugacities. Pure endpoints are supported.
"""
function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = _positive(T_K,"T_K")
    f = _explicit(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    _require(length(f.m)==2,"bubble point requires two components")
    x = _composition(x_liquid,2)
    return _safe(() -> _bubble(f,T,x))
end

function resol_sys2x2(q::NamedTuple)
    A = q.A
    _require(A isa AbstractMatrix && size(A)==(2,2),"A must be 2 by 2")
    _require(all(t -> t isa Real && isfinite(t),A),"A must be finite")
    B = _vec(q.B,"B")
    _require(length(B)==2,"B must have two elements")
    a = Matrix{Float64}(A)
    detA = a[1,1]*a[2,2]-a[2,1]*a[1,2]
    if detA == 0 || !isfinite(detA)
        return (converged=false,message="singular 2 by 2 system")
    end
    X = [(B[1]*a[2,2]-B[2]*a[1,2])/detA,
         (a[1,1]*B[2]-a[2,1]*B[1])/detA]
    return (converged=all(isfinite,X),X=X,det=detA)
end