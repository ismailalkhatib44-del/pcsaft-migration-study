# A bubble calculation fixes the liquid composition and solves the two
# log-fugacity equalities in log pressure and vapor log mole-fraction ratio.
# The pressure coordinate is scaled by the fixed liquid RT/b.

@inline function _logistic_pair(w)
    t = exp(-abs(w))
    if w >= 0.0
        return (1.0/(1.0+t),t/(1.0+t))
    else
        return (t/(1.0+t),1.0/(1.0+t))
    end
end

@inline function _logsum(a,b)
    h = max(a,b)
    return h+log1p(exp(-abs(a-b)))
end

function _bubble_failure()
    return (P_Pa=NaN, y_vapor=[NaN,NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false)
end

function _bubble_result(P,y,rl,rv)
    sy = y[1]+y[2]
    return (P_Pa=P, y_vapor=[y[1]/sy,y[2]/sy],
            rho_liquid_mol_m3=rl, rho_vapor_mol_m3=rv,
            converged=true)
end

# Pure endpoints have only one independent fugacity equation.
function _sat_difference(c, bl, bv, p)
    el = _root(c,bl,p)
    ev = _root(c,bv,p)
    if !(isfinite(el) && isfinite(ev) && el > ev > 0.0)
        return nothing
    end
    al = _mechanics(c,el).a
    av = _mechanics(c,ev).a
    diff = av-al+p/ev-p/el+log(ev/el)
    return (diff=diff, el=el, ev=ev)
end

function _pure_bubble(T,x,c,branches)
    length(branches) >= 2 || return _bubble_failure()
    bl = last(branches)
    bv = first(branches)
    lower = max(0.0,bl.pmin,bv.pmin)
    upper = min(bl.pmax,bv.pmax)
    upper > lower || return _bubble_failure()
    span = upper-lower
    hi = upper-1.0e-11*span
    h = _sat_difference(c,bl,bv,hi)
    h === nothing && return _bubble_failure()
    h.diff >= 0.0 || return _bubble_failure()

    if lower > 0.0
        lo = lower+1.0e-11*span
    else
        lo = 0.01*hi
    end
    l = _sat_difference(c,bl,bv,lo)
    if lower == 0.0
        for _ in 1:45
            l !== nothing && l.diff <= 0.0 && break
            lo *= 0.1
            l = _sat_difference(c,bl,bv,lo)
        end
    end
    (l !== nothing && l.diff <= 0.0) || return _bubble_failure()

    for _ in 1:100
        p = exp(0.5*(log(lo)+log(hi)))
        u = _sat_difference(c,bl,bv,p)
        u === nothing && return _bubble_failure()
        if abs(u.diff) < 2.0e-11 && u.el > (1.0+1.0e-6)*u.ev
            return _bubble_result(p*R*T/c.b,x,u.el/c.b,u.ev/c.b)
        end
        if u.diff > 0.0
            hi = p
        else
            lo = p
        end
    end
    return _bubble_failure()
end

# Only pressure intervals shared by the selected branches are usable.
# Initial guesses may be projected into this interval. Newton trials
# outside it are rejected and retried with a shorter step.
function _bubble_trial(prob, s, w, initial=false)
    isfinite(s) && isfinite(w) && abs(w) < 700.0 || return nothing
    y = _logistic_pair(w)
    cv = _mix(prob.f,prob.T,y)
    branches = _branches(cv)
    isempty(branches) && return nothing
    bv = first(branches)
    bl = prob.bl
    ratio = cv.b/prob.cl.b
    pmin = max(0.0,bl.pmin,bv.pmin/ratio)
    pmax = min(bl.pmax,bv.pmax/ratio)
    pmax > pmin || return nothing
    p = exp(s)
    if initial
        if p <= pmin
            p = pmin+min(0.1*(pmax-pmin),max(1.0e-8,0.04*pmin))
        elseif p >= pmax
            p = pmax-0.08*(pmax-pmin)
        end
        s = log(p)
    end
    pmin < p < pmax || return nothing
    el = _root(prob.cl,bl,p)
    ev = _root(cv,bv,p*ratio)
    isfinite(el) && isfinite(ev) && el > 0.0 && ev > 0.0 || return nothing

    l = _point(prob.f,prob.T,prob.x,prob.cl,el,p)
    v = _point(prob.f,prob.T,y,cv,ev,p*ratio)
    l.D > 0.0 && v.D > 0.0 || return nothing
    l.rho > v.rho || return nothing
    f1 = log(y[1])-prob.logx1+v.ln1-l.ln1
    f2 = log(y[2])-prob.logx2+v.ln2-l.ln2
    all(isfinite,(f1,f2,l.vol,v.vol,l.stiff,v.stiff)) || return nothing

    # Dividing by the distance to the homogeneous solution discourages
    # Newton convergence to y=x with identical densities.
    separation = log(l.rho/v.rho)
    scale = min(1.0,separation+abs(y[1]-prob.x[1]))
    scale > 1.0e-10 || return nothing
    merit = max(abs(f1),abs(f2))/scale
    return (s=s,w=w,p=p,y=y,l=l,v=v,f1=f1,f2=f2,
            merit=merit,separation=separation)
end

function _bubble_step(prob,u,ds,dw)
    isfinite(ds) && isfinite(dw) || return nothing
    fraction = min(1.0,2.5/max(abs(ds),1.0e-30),
                   4.0/max(abs(dw),1.0e-30))
    for _ in 1:18
        v = _bubble_trial(prob,u.s+fraction*ds,u.w+fraction*dw)
        if v !== nothing && v.merit < u.merit*(1.0-1.0e-4*fraction)
            return v
        end
        fraction *= 0.5
    end
    return nothing
end

function _bubble_newton(prob,s,w)
    u = _bubble_trial(prob,s,w,true)
    u === nothing && return nothing
    for _ in 1:45
        if u.merit <= 3.0e-10
            if u.separation > 1.0e-5 && u.v.stiff > 0.0 &&
               u.l.stiff > 0.0
                return _bubble_result(u.p*R*prob.T/prob.cl.b,
                                      u.y,u.l.rho,u.v.rho)
            end
            return nothing
        end
        y1,y2 = u.y
        meanres = y1*u.f1+y2*u.f2
        diffres = u.f1-u.f2

        # Gibbs-Duhem eliminates the composition derivative in the
        # vapor-weighted row of the logarithmic fugacity Jacobian.
        B = u.v.Z-u.l.Z-(y1-prob.x[1])*u.l.vol
        next = nothing
        if abs(B) > 1.0e-12 && abs(u.v.stiff) > 1.0e-12
            ds = -meanres/B
            dw = (-diffres-(u.v.vol-u.l.vol)*ds)/u.v.stiff
            next = _bubble_step(prob,u,ds,dw)
        end
        if next === nothing
            # A damped ideal-vapor update is useful when a starting
            # composition is near a spinodal.
            next = _bubble_step(prob,u,-meanres,-diffres)
        end
        next === nothing && return nothing
        u = next
    end
    return nothing
end

# Get a pressure and composition estimate from the liquid fugacities
# with a dilute vapor as the first approximation.
function _liquid_seed(prob,p)
    p > 0.0 || return nothing
    el = _root(prob.cl,prob.bl,p)
    isfinite(el) || return nothing
    l = _point(prob.f,prob.T,prob.x,prob.cl,el,p)
    a = prob.logx1+l.ln1
    b = prob.logx2+l.ln2
    s = log(p)+_logsum(a,b)
    w = a-b
    all(isfinite,(s,w)) || return nothing
    return (s=s,w=w)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute isothermal binary vapor-liquid coexistence at a specified
liquid composition. Returns converged=false if no distinct, locally
stable phase pair is obtained.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T,x,f = _inputs(T_K,x_liquid,m,sigma_A,epsilon_K,kij)
    f.n == 2 || throw(DimensionMismatch("bubble_point requires two components"))
    _vector(molar_mass_g_mol,2,"molar_mass_g_mol")
    cl = _checked_mix(f,T,x)
    branches = _branches(cl)
    isempty(branches) && return _bubble_failure()

    if x[1] == 0.0 || x[2] == 0.0 ||
       (f.m1 == f.m2 && f.s1 == f.s2 && f.e1 == f.e2 && f.e12 == f.e1)
        return _pure_bubble(T,x,cl,branches)
    end

    bl = last(branches)
    bl.pmax > 0.0 || return _bubble_failure()
    prob = (f=f,T=T,x=x,cl=cl,bl=bl,logx1=log(x[1]),logx2=log(x[2]))
    wx = prob.logx1-prob.logx2

    # Begin near the low-pressure end of the dense branch when one
    # exists. Additional packing-fraction seeds cover mixtures whose
    # liquid-composition isotherm has no separated spinodals.
    pressures = Float64[]
    if bl.lo > 0.0
        lower = max(0.0,bl.pmin)
        push!(pressures,lower+min(0.05*(bl.pmax-lower),
                                  max(1.0e-6,0.025*lower)))
    end
    for eta in (0.26,0.20,0.32,0.15,0.38,0.10,0.44)
        if bl.lo < eta < bl.hi
            p = _mechanics(cl,eta).p
            p > 0.0 && push!(pressures,p)
        end
    end

    for p in pressures
        seed = _liquid_seed(prob,p)
        seed === nothing && continue
        answer = _bubble_newton(prob,seed.s,seed.w)
        answer !== nothing && return answer
        if abs(log(p)-seed.s) > 0.15
            answer = _bubble_newton(prob,log(p),seed.w)
            answer !== nothing && return answer
        end
    end

    # Alternative starting vapor enrichments for strongly asymmetric
    # or nonideal pairs. Both component orders are treated symmetrically.
    for eta in (0.24,0.17,0.31)
        if !(bl.lo < eta < bl.hi)
            continue
        end
        p = _mechanics(cl,eta).p
        p > 0.0 || continue
        for shift in (2.0,-2.0,5.0,-5.0,0.0,9.0,-9.0)
            answer = _bubble_newton(prob,log(p),wx+shift)
            answer !== nothing && return answer
        end
    end

    # A dense branch may start above all of the packing-fraction seeds.
    if !isempty(pressures)
        p = first(pressures)
        seed = _liquid_seed(prob,p)
        if seed !== nothing
            for shift in (1.5,-1.5,4.0,-4.0,8.0,-8.0)
                answer = _bubble_newton(prob,seed.s,wx+shift)
                answer !== nothing && return answer
            end
        end
    end
    return _bubble_failure()
end