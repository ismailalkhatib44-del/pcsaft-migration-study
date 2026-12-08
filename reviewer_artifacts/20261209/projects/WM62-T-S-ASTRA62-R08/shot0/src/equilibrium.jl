# Binary isothermal bubble solver. Variables are log pressure and the
# log ratio of vapor mole fractions. Residuals are log fugacity ratios.

function _solve2(a,b,c,d,r,s)
    det = a*d-b*c
    isfinite(det) && det != 0 ||
        throw(ArgumentError("singular or nonfinite 2 by 2 system"))
    return ((r*d-b*s)/det,(a*s-c*r)/det)
end

function resol_sys2x2(q::NamedTuple)
    A = q.A
    A isa AbstractMatrix && size(A) == (2,2) ||
        throw(ArgumentError("A must be a 2 by 2 matrix"))
    B = _vector(q.B,"B")
    length(B) == 2 || throw(ArgumentError("B must have two entries"))
    a = Matrix{Float64}(A)
    all(isfinite,a) || throw(ArgumentError("nonfinite matrix"))
    v,w = _solve2(a[1,1],a[1,2],a[2,1],a[2,2],B[1],B[2])
    all(isfinite,(v,w)) || throw(ErrorException("nonfinite linear solution"))
    return (converged=true,X=[v,w])
end

function _vapor_composition(u,x)
    if x[1] == 0 || x[2] == 0
        return copy(x)
    elseif u >= 0
        r = exp(-u)
        return [1/(1+r),r/(1+r)]
    else
        r = exp(u)
        return [r/(1+r),1/(1+r)]
    end
end

function _phase_mu(c,e)
    z = _z(c,e)
    a = _ares(c,e)
    return _chemical(c,e,z,a)
end

function _bubble_eval(cl,liquidspan,lp,u)
    abs(u) < 700 && -700 < lp < 700 || return nothing
    P = exp(lp)
    x = cl.x
    y = _vapor_composition(u,x)
    el = _root(cl,liquidspan,P)
    isfinite(el) && el > 0 || return nothing
    cv = _prepare(cl.T,y,cl.p)
    spans = _intervals(cv)
    isempty(spans) && return nothing
    ev = _root(cv,first(spans),P)
    isfinite(ev) && ev > 0 || return nothing
    rl = el/cl.scale
    rv = ev/cv.scale
    # Exclude the omnipresent identical-phase solution.
    rl > rv*(1+1e-5) || return nothing
    ml = _phase_mu(cl,el)
    mv = _phase_mu(cv,ev)
    lr = log(rl/rv)
    if x[1] == 0 || x[2] == 0
        k = x[1] == 0 ? 2 : 1
        f1 = lr+ml[k]-mv[k]
        f2 = u
    else
        f1 = log(x[1]/y[1])+lr+ml[1]-mv[1]
        f2 = log(x[2]/y[2])+lr+ml[2]-mv[2]
    end
    all(isfinite,(f1,f2,rl,rv)) || return nothing
    return (f1=f1,f2=f2,err=max(abs(f1),abs(f2)),P=P,
            y=y,rl=rl,rv=rv,el=el,ev=ev)
end

function _bubble_column(cl,span,lp,u,r,by_pressure)
    h = 2e-5
    for j in 1:8
        dl = by_pressure ? h : 0.0
        du = by_pressure ? 0.0 : h
        rp = _bubble_eval(cl,span,lp+dl,u+du)
        rm = _bubble_eval(cl,span,lp-dl,u-du)
        if rp !== nothing && rm !== nothing
            return ((rp.f1-rm.f1)/(2*h),(rp.f2-rm.f2)/(2*h))
        elseif rp !== nothing
            return ((rp.f1-r.f1)/h,(rp.f2-r.f2)/h)
        elseif rm !== nothing
            return ((r.f1-rm.f1)/h,(r.f2-rm.f2)/h)
        end
        h /= 4
    end
    return nothing
end

function _bubble_newton(cl,span,lp,u)
    r = _bubble_eval(cl,span,lp,u)
    r === nothing && return nothing
    for iter in 1:100
        if r.err < 2e-10
            return (converged=true,P_Pa=r.P,y_vapor=r.y,
                    rho_liquid_mol_m3=r.rl,rho_vapor_mol_m3=r.rv,
                    iterations=iter,residual=r.err)
        end
        col1 = _bubble_column(cl,span,lp,u,r,true)
        col2 = _bubble_column(cl,span,lp,u,r,false)
        (col1 === nothing || col2 === nothing) && return nothing
        a,c = col1
        b,d = col2
        det = a*d-b*c
        isfinite(det) && abs(det) > 1e-15 || return nothing
        dl,du = _solve2(a,b,c,d,-r.f1,-r.f2)
        all(isfinite,(dl,du)) || return nothing
        multiplier = min(1.0,2.0/max(abs(dl),1e-30),5.0/max(abs(du),1e-30))
        accepted = false
        for j in 1:26
            lnew = lp+multiplier*dl
            unew = u+multiplier*du
            trial = _bubble_eval(cl,span,lnew,unew)
            if trial !== nothing && trial.err < r.err
                lp,u,r = lnew,unew,trial
                accepted = true
                break
            end
            multiplier /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(reason)
    return (converged=false,P_Pa=NaN,y_vapor=[NaN,NaN],
            rho_liquid_mol_m3=NaN,rho_vapor_mol_m3=NaN,
            iterations=0,residual=Inf,reason=reason)
end

function _bubble(T,x,p; seed=nothing)
    length(x) == 2 || throw(ArgumentError("bubble point requires two components"))
    cl = _prepare(T,x,p)
    spans = _intervals(cl)
    isempty(spans) && return _bubble_failure("no liquid density interval")
    span = last(spans)
    low = max(0.0,_pressure(cl,span[1]))
    high = _pressure(cl,span[2])
    high > low || return _bubble_failure("empty liquid pressure interval")
    pure = x[1] == 0 || x[2] == 0

    if seed !== nothing
        ps,ys = seed
        if isfinite(ps) && ps > 0 && (pure || 0 < ys < 1)
            us = pure ? 0.0 : log(ys)-log1p(-ys)
            result = _bubble_newton(cl,span,log(ps),us)
            result !== nothing && return result
        end
    end

    # Estimate partial pressures from a dense reference state. This is
    # an initialization from the same EOS, with an ideal vapor seed.
    refP = max(low+max(1e-7*cl.pscale,1e-5*low),1e-9*cl.pscale)
    if span[1] == 0
        refP = max(refP,0.075*cl.pscale)
    end
    refP = min(refP,0.999999*high)
    eref = _root(cl,span,refP)
    seeds = Tuple{Float64,Float64}[]
    if isfinite(eref) && eref > 0
        mu = _phase_mu(cl,eref)
        base = log(eref*cl.pscale)
        if pure
            k = x[1] == 0 ? 2 : 1
            lp0 = base+mu[k]
            u0 = 0.0
        else
            f1 = log(x[1])+base+mu[1]
            f2 = log(x[2])+base+mu[2]
            mm = max(f1,f2)
            lp0 = mm+log(exp(f1-mm)+exp(f2-mm))
            u0 = f1-f2
        end
        for factor in (0.85,1.0,0.5,0.2,1.25,0.05,0.01)
            pp = max(low+max(1e-7*cl.pscale,1e-6*low),exp(lp0)*factor)
            if isfinite(pp) && 0 < pp < high && isfinite(u0)
                push!(seeds,(log(pp),u0))
            end
        end
    end

    # Additional seeds permit asymmetric and near-critical mixtures.
    ux = pure ? 0.0 : log(x[1])-log(x[2])
    for fraction in (0.005,0.02,0.04,0.065,0.10,0.16,0.25,0.4)
        pp = max(low+1e-6*cl.pscale,fraction*cl.pscale)
        if 0 < pp < high
            for delta in (0.0,2.0,-2.0,5.0,-5.0)
                pure && delta != 0 && continue
                push!(seeds,(log(pp),ux+delta))
            end
        end
    end
    for (lp,u) in seeds
        answer = _bubble_newton(cl,span,lp,u)
        answer !== nothing && return answer
    end
    return _bubble_failure("distinct liquid and vapor roots satisfying both fugacity equations were not found")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal bubble pressure. A failed solve returns converged=false
and NaN physical outputs. Pure endpoints are treated as saturation problems.
"""
function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = _positive(T_K,"T_K")
    p = _parameters(m,sigma_A,epsilon_K,molar_mass_g_mol,kij,SI)
    length(p.m) == 2 || throw(ArgumentError("exactly two components required"))
    x = _composition(x_liquid,2)
    return _bubble(T,x,p)
end