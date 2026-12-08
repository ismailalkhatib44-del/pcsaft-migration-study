function solve2(a,b,c,d,u,v)
    det = a*d-c*b
    scale = abs(a*d)+abs(c*b)
    isfinite(det) && abs(det) > 8*eps(Float64)*scale ||
        throw(NoSolution("singular two by two system"))
    return ((u*d-v*b)/det,(a*v-c*u)/det)
end

function resol_sys2x2(q::NamedTuple)
    A = q.A
    B = vector64(q.B,"B")
    A isa AbstractMatrix && size(A) == (2,2) && length(B) == 2 ||
        throw(ArgumentError("expected a 2 by 2 matrix and a length-two vector"))
    all(isfinite,A) || throw(ArgumentError("nonfinite matrix"))
    return guarded() do
        x,y = solve2(Float64(A[1,1]),Float64(A[1,2]),
                     Float64(A[2,1]),Float64(A[2,2]),B[1],B[2])
        (converged=true,X=[x,y])
    end
end

# Composition is parameterized by log(y1/y2) to preserve both fractions.
function vapor_composition(w)
    if w >= 0
        v = exp(-w)
        return [1/(1+v),v/(1+v)]
    else
        v = exp(w)
        return [v/(1+v),1/(1+v)]
    end
end

# Eliminate pressure with the vapor EOS, then eliminate liquid density
# on its high-density branch. The log fugacity equations become
# log(x_i*rhoL/y_i/rhoV) + muL_i - muV_i = 0.
function bubble_trial(cL,span,u,w)
    isfinite(u) && isfinite(w) && abs(w) < 700 || return nothing
    rv = exp(u)
    isfinite(rv) && rv > 0 || return nothing
    y = vapor_composition(w)
    cV = prepare(cL.T,y,cL.p,cL.units)
    ev = rv*cV.h
    0 < ev < ETA_MAX || return nothing
    zv = zfactor(cV,ev)
    zv > 0 && pressure_slope(cV,ev) > 0 || return nothing
    target = rv*zv*cL.h
    el = invert_span(cL,span,target)
    el === nothing && return nothing
    rl = el/cL.h
    rl > rv*(1+1e-6) && pressure_slope(cL,el) > 0 || return nothing
    _,zl,ml = chemical(cL,el)
    _,_,mv = chemical(cV,ev)
    zl > 0 || return nothing
    lr = log(rl/rv)
    f1 = log(cL.x[1])-log(y[1])+lr+ml[1]-mv[1]
    f2 = log(cL.x[2])-log(y[2])+lr+ml[2]-mv[2]
    gap = 1-rv/rl
    g1 = (cL.x[1]*f1+cL.x[2]*f2)/gap
    g2 = (f1-f2)/gap
    P = rv*zv*cL.units.Rpressure*cL.T
    isfinite(g1) && isfinite(g2) && isfinite(P) || return nothing
    return (g1=g1,g2=g2,norm=max(abs(g1),abs(g2)),P=P,y=y,rv=rv,rl=rl,
            ev=ev,el=el,cV=cV,raw=max(abs(f1),abs(f2)))
end

function trial_derivative(cL,span,u,w,r,which)
    h = 1e-5
    for k in 1:7
        du,dw = which == 1 ? (h,0.0) : (0.0,h)
        a = bubble_trial(cL,span,u-du,w-dw)
        b = bubble_trial(cL,span,u+du,w+dw)
        if a !== nothing && b !== nothing
            return ((b.g1-a.g1)/(2*h),(b.g2-a.g2)/(2*h))
        elseif b !== nothing
            return ((b.g1-r.g1)/h,(b.g2-r.g2)/h)
        elseif a !== nothing
            return ((r.g1-a.g1)/h,(r.g2-a.g2)/h)
        end
        h *= 0.2
    end
    return nothing
end

function bubble_newton(cL,span,u,w)
    r = bubble_trial(cL,span,u,w)
    r === nothing && return nothing
    for it in 1:70
        if r.norm < 2e-10
            # Reject a coincident phase or a high-density vapor impostor.
            vs = stable_spans(r.cV)
            r.ev <= first(vs)[2]+1e-10 || return nothing
            abs(pressure_at(cL,r.el)-r.P) <= max(2e-7*r.P,2e-4) || return nothing
            return (converged=true,P_Pa=r.P,y_vapor=r.y,
                    rho_liquid_mol_m3=r.rl,rho_vapor_mol_m3=r.rv,
                    iterations=it,log_fugacity_residual=r.raw)
        end
        a = trial_derivative(cL,span,u,w,r,1)
        b = trial_derivative(cL,span,u,w,r,2)
        (a === nothing || b === nothing) && return nothing
        det = a[1]*b[2]-a[2]*b[1]
        isfinite(det) && abs(det) > 1e-15 || return nothing
        du = (-r.g1*b[2]+r.g2*b[1])/det
        dw = (-a[1]*r.g2+a[2]*r.g1)/det
        scale = max(1.0,abs(du)/2.5,abs(dw)/5.0)
        du /= scale
        dw /= scale
        ok = false
        step = 1.0
        for j in 1:25
            un = u+step*du
            wn = w+step*dw
            t = bubble_trial(cL,span,un,wn)
            if t !== nothing && t.norm < r.norm
                u,w,r = un,wn,t
                ok = true
                break
            end
            step *= 0.5
        end
        ok || return nothing
    end
    return nothing
end

# Equal fugacities for a pure endpoint or an exactly identical pair.
function saturation(c,spans)
    length(spans) >= 2 || throw(NoSolution("no separate pure vapor and liquid branches"))
    vl = first(spans)
    ll = last(spans)
    pmax = min(scaled_pressure(c,vl[2]),scaled_pressure(c,ll[2]))
    pmin = max(0.0,scaled_pressure(c,ll[1]))
    pmax > pmin || throw(NoSolution("no overlapping phase pressures"))
    function diff(p)
        ev = invert_span(c,vl,p)
        el = invert_span(c,ll,p)
        (ev === nothing || el === nothing) && return nothing
        zv,zl = zfactor(c,ev),zfactor(c,el)
        val = reduced(c,el)-reduced(c,ev)+zl-zv+log(el/ev)
        return (f=val,ev=ev,el=el)
    end
    hi = pmax-(pmax-pmin)*1e-10
    lo = pmin > 0 ? pmin+(pmax-pmin)*1e-10 : pmax*1e-14
    a,b = diff(lo),diff(hi)
    (a === nothing || b === nothing || a.f*b.f > 0) &&
        throw(NoSolution("pure saturation root is not bracketed"))
    for it in 1:120
        p = exp((log(lo)+log(hi))/2)
        r = diff(p)
        r === nothing && throw(NoSolution("pure saturation branch lost"))
        if abs(r.f) < 2e-10
            r.el > r.ev*(1+1e-6) || throw(NoSolution("coincident saturation phases"))
            return (converged=true,P_Pa=p*c.units.Rpressure*c.T/c.h,
                    y_vapor=copy(c.x),rho_liquid_mol_m3=r.el/c.h,
                    rho_vapor_mol_m3=r.ev/c.h,iterations=it,
                    log_fugacity_residual=abs(r.f))
        end
        if signbit(a.f) == signbit(r.f)
            lo = p
            a = r
        else
            hi = p
        end
    end
    throw(NoSolution("pure saturation iteration limit"))
end

function bubble_internal(cL; guess=nothing)
    spans = stable_spans(cL)
    x = cL.x
    p = cL.p
    if minimum(x) == 0 ||
       (p.m[1] == p.m[2] && p.sigma[1] == p.sigma[2] &&
        p.energy[1] == p.energy[2] && p.kij[1,2] == 0)
        return saturation(cL,spans)
    end
    span = last(spans)
    if guess !== nothing
        u,w = guess
        r = bubble_newton(cL,span,u,w)
        r !== nothing && return r
    end
    # The low-pressure liquid chemical potentials supply an ideal-vapor
    # initialization directly from PC-SAFT, without critical-property fits.
    floorp = max(0.0,scaled_pressure(cL,span[1]))
    seed = invert_span(cL,span,floorp+1e-5)
    if seed === nothing || seed < 0.08
        seed = clamp(0.30,span[1]+1e-7,span[2]-1e-7)
    end
    _,_,mu = chemical(cL,seed)
    wx = log(x[1])-log(x[2])
    w0 = clamp(wx+mu[1]-mu[2],-650.0,650.0)
    l1 = log(x[1])+mu[1]
    l2 = log(x[2])+mu[2]
    z = max(l1,l2)
    u0 = log(seed/cL.h)+z+log(exp(l1-z)+exp(l2-z))
    if floorp > 0
        u0 = max(u0,log(1.05*floorp/cL.h))
    end
    for w in (w0,wx+(w0-wx)*0.5,wx,wx+2.0,wx-2.0,wx+5.0,wx-5.0)
        cv = prepare(cL.T,vapor_composition(w),p,cL.units)
        for u in (u0,u0-0.7,u0+0.6,log(0.015/cv.h),log(0.05/cv.h),
                  log(0.09/cv.h),log(0.13/cv.h),log(0.17/cv.h),
                  log(0.22/cv.h),log(0.27/cv.h))
            r = bubble_newton(cL,span,u,w)
            r !== nothing && return r
        end
    end
    throw(NoSolution("no distinct mechanically stable bubble point found"))
end

function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = positive(T_K,"T_K")
    p = parameters(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    length(p.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = fractions(x_liquid,2)
    return guarded() do
        bubble_internal(prepare(T,x,p))
    end
end