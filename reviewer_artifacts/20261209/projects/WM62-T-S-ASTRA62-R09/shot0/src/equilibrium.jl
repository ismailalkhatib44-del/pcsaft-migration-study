# Bubble calculations use equality of the two component fugacities.
# The independent variables are log(P) and log(y1/y2). The latter
# ensures positive, normalized vapor fractions throughout the iteration.

function _solve2(a,b,c,d,u,v)
    det = a*d-b*c
    isfinite(det) && abs(det) > 8*eps(Float64)*max(abs(a*d),abs(b*c),1e-300) ||
        return nothing
    ((u*d-b*v)/det,(a*v-c*u)/det)
end

function resol_sys2x2(q::NamedTuple)
    A = Matrix{Float64}(q.A)
    B = _vector(q.B,"B")
    size(A) == (2,2) && length(B) == 2 ||
        throw(DimensionMismatch("expected 2 by 2 A and two entries in B"))
    all(isfinite,A) || throw(ArgumentError("nonfinite coefficient"))
    z = _solve2(A[1,1],A[1,2],A[2,1],A[2,2],B[1],B[2])
    z === nothing && return (converged=false,reason="singular linear system")
    (converged=true,X=[z[1],z[2]])
end

function _logistic_pair(v)
    if v >= 0
        t = exp(-v)
        return [1/(1+t), t/(1+t)]
    end
    t = exp(v)
    [t/(1+t), 1/(1+t)]
end

function _phase_mu(T,P,x,p,c,br,ph,units)
    e = _root_at(T,P,c,ph,units; branches=br,strict=true)
    e === nothing && return nothing
    e > 0 && _slope(c,e) > 0 || return nothing
    rho = e/c.vol
    ar,z0 = _az(c,e)
    z = P/(rho*units.rp*T)
    abs(z-z0) <= max(2e-8*z,2e-12) || return nothing
    mu = _chemical(T,rho,x,p,units,ar,z)
    (rho=rho, z=z, mu=mu, lp=mu .- log(z), eta=e)
end

function _bubble_trial(T,x,p,cl,bl,lp,v,units)
    isfinite(lp) && isfinite(v) && -700 < lp < 700 && abs(v) < 700 ||
        return nothing
    P = exp(lp)
    y = _logistic_pair(v)
    l = _phase_mu(T,P,x,p,cl,bl,:liquid,units)
    l === nothing && return nothing
    cv = _prepare(T,y,p,units)
    bv = _branches(cv)
    isempty(bv) && return nothing
    g = _phase_mu(T,P,y,p,cv,bv,:vapor,units)
    g === nothing && return nothing
    g.rho < l.rho*(1-1e-6) || return nothing
    r1 = log(x[1])-log(y[1])+l.lp[1]-g.lp[1]
    r2 = log(x[2])-log(y[2])+l.lp[2]-g.lp[2]
    all(isfinite,(r1,r2)) || return nothing
    (r1=r1,r2=r2,err=max(abs(r1),abs(r2)),l=l,g=g,y=y,P=P)
end

function _bubble_result(t,it)
    (converged=true,P_Pa=t.P,y_vapor=t.y,
     rho_liquid_mol_m3=t.l.rho,rho_vapor_mol_m3=t.g.rho,
     lnphi_liquid=t.l.lp,lnphi_vapor=t.g.lp,
     residual=max(abs(t.r1),abs(t.r2)),iterations=it)
end

function _bubble_newton(T,x,p,cl,bl,P0,v0,units)
    lp,v = log(P0),v0
    trial = (a,b) -> _bubble_trial(T,x,p,cl,bl,a,b,units)
    t = trial(lp,v)
    t === nothing && return nothing
    for it in 1:70
        if t.err < 2e-9
            return _bubble_result(t,it)
        end
        # One-sided differences adapt to the spinodal boundaries.
        h = 2e-5
        tp = trial(lp+h,v)
        hp = h
        if tp === nothing
            hp = -h
            tp = trial(lp+hp,v)
        end
        ty = trial(lp,v+h)
        hy = h
        if ty === nothing
            hy = -h
            ty = trial(lp,v+hy)
        end
        delta = nothing
        if tp !== nothing && ty !== nothing
            a = (tp.r1-t.r1)/hp
            b = (ty.r1-t.r1)/hy
            c = (tp.r2-t.r2)/hp
            d = (ty.r2-t.r2)/hy
            delta = _solve2(a,b,c,d,-t.r1,-t.r2)
        end
        if delta === nothing
            # Gibbs-Duhem weighted pressure step, ideal mixing preconditioner.
            delta = ((t.y[1]*t.r1+t.y[2]*t.r2)/max(t.g.z-t.l.z,0.03),
                     t.r1-t.r2)
        end
        dp,dv = delta
        all(isfinite,(dp,dv)) || return nothing
        scale = min(1.0,2.0/max(abs(dp),1e-30),4.0/max(abs(dv),1e-30))
        accepted = false
        for j in 1:25
            a,b = lp+scale*dp,v+scale*dv
            t2 = trial(a,b)
            if t2 !== nothing && t2.err < t.err
                lp,v,t = a,b,t2
                accepted = true
                break
            end
            scale *= 0.5
        end
        accepted || return nothing
    end
    nothing
end

# A pure endpoint is the nontrivial saturation solution of the same EOS.
function _pure_bubble(T,x,p,units)
    c = _prepare(T,x,p,units)
    br = _branches(c)
    length(br) >= 2 ||
        return (converged=false,reason="no separated pure-fluid branches")
    k = argmax(x)
    scale = units.rp*T/c.vol
    pmin = max(0.0,_pz(c,last(br)[1])*scale)
    pmax = _pz(c,first(br)[2])*scale
    pmax > pmin || return (converged=false,reason="empty saturation interval")
    lower = max(pmin+(pmax-pmin)*1e-10,pmax*1e-12)
    upper = pmax-(pmax-pmin)*1e-10
    function f(lp)
        P = exp(lp)
        l = _phase_mu(T,P,x,p,c,br,:liquid,units)
        g = _phase_mu(T,P,x,p,c,br,:vapor,units)
        (l === nothing || g === nothing) && return NaN
        l.lp[k]-g.lp[k]
    end
    old = NaN
    oldp = NaN
    for lp in range(log(lower),stop=log(upper),length=140)
        val = f(lp)
        if isfinite(val) && isfinite(old) && old*val <= 0
            root = _bisect(f,oldp,lp,old,val)
            P = exp(root)
            l = _phase_mu(T,P,x,p,c,br,:liquid,units)
            g = _phase_mu(T,P,x,p,c,br,:vapor,units)
            if l !== nothing && g !== nothing && l.rho > g.rho*(1+1e-6)
                r = l.lp[k]-g.lp[k]
                abs(r) < 1e-7 || continue
                return _bubble_result((P=P,y=copy(x),l=l,g=g,r1=r,r2=r),0)
            end
        end
        if isfinite(val)
            old,oldp = val,lp
        end
    end
    (converged=false,reason="pure-fluid saturation fugacity was not bracketed")
end

function _bubble(T,x,p,units=SI; guess=nothing)
    length(x) == 2 || throw(DimensionMismatch("binary bubble point requires two components"))
    minimum(x) == 0 && return _pure_bubble(T,x,p,units)
    cl = _prepare(T,x,p,units)
    bl = _branches(cl)
    isempty(bl) && return (converged=false,reason="no liquid pressure branch")
    if guess !== nothing
        P0,y0 = guess
        if isfinite(P0) && P0 > 0 && 0 < y0 < 1
            ans = _bubble_newton(T,x,p,cl,bl,P0,log(y0/(1-y0)),units)
            ans !== nothing && return ans
        end
    end
    scale = units.rp*T/cl.vol
    pmin = max(0.0,_pz(cl,last(bl)[1])*scale)
    # Estimate vapor composition from liquid fugacity, starting on the
    # dense branch close to its low-pressure end.
    seeds = Tuple{Float64,Float64}[]
    if length(bl) > 1
        pm = _pz(cl,first(bl)[2])*scale
        push!(seeds,(pmin+max(1e-5*scale,0.03*max(pm-pmin,0.0)),0.0))
        push!(seeds,(pmin+max(1e-6*scale,0.45*max(pm-pmin,0.0)),0.0))
    else
        for e in (0.28,0.22,0.34,0.17,0.40)
            pressure = _pz(cl,e)*scale
            pressure > 0 && push!(seeds,(pressure,0.0))
        end
    end
    for (pref,unused) in seeds
        l = _phase_mu(T,pref,x,p,cl,bl,:liquid,units)
        l === nothing && continue
        t1 = log(x[1])+l.lp[1]
        t2 = log(x[2])+l.lp[2]
        v = clamp(t1-t2,-650.0,650.0)
        mx = max(t1,t2)
        estimate = pref*exp(clamp(mx+log(exp(t1-mx)+exp(t2-mx)),-650.0,650.0))
        for vv in (v,0.75*v+0.25*log(x[1]/x[2]),log(x[1]/x[2]))
            y = _logistic_pair(vv)
            cv = _prepare(T,y,p,units)
            bv = _branches(cv)
            isempty(bv) && continue
            cap = _pz(cv,first(bv)[2])*units.rp*T/cv.vol
            cap > pmin || continue
            # An artificial high-density pressure cap on a monotonic
            # isotherm must not set the low-pressure starting scale.
            top = min(cap, max(3*estimate,3*pref,pmin+0.10*scale))
            top > pmin || continue
            low = pmin + min(0.01*(top-pmin),max(1e-10*scale,0.01*estimate))
            high = top - 0.005*(top-pmin)
            low < high || continue
            for P0 in (clamp(estimate,low,high),clamp(pref,low,high),
                       pmin+0.5*(top-pmin),pmin+0.85*(top-pmin))
                ans = _bubble_newton(T,x,p,cl,bl,P0,vv,units)
                ans !== nothing && return ans
            end
        end
    end
    # Additional seeds are useful when the liquid mixture is above its
    # fixed-composition critical temperature but has a binary coexistence.
    vx = log(x[1]/x[2])
    for shift in (2.0,-2.0,5.0,-5.0)
        v = clamp(vx+shift,-650.0,650.0)
        cv = _prepare(T,_logistic_pair(v),p,units)
        bv = _branches(cv)
        isempty(bv) && continue
        cap = min(_pz(cv,first(bv)[2])*units.rp*T/cv.vol,pmin+0.5*scale)
        cap > pmin || continue
        for f in (0.1,0.4,0.75,0.95)
            ans = _bubble_newton(T,x,p,cl,bl,pmin+f*(cap-pmin),v,units)
            ans !== nothing && return ans
        end
    end
    (converged=false,reason="no distinct liquid-vapor fugacity solution converged")
end

function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = _positive(T_K,"T_K")
    p = _parameters(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    x = _composition(x_liquid,length(p.m))
    _bubble(T,x,p)
end