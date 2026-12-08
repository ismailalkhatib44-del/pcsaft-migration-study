# The Newton variables are log vapor molar density and log(y1/y2).
# Pressure equality is imposed by solving on the dense liquid branch.
# Log fugacity differences can then be evaluated without subtracting log Z
# from very large liquid chemical potentials at low pressures.

function _solve2(a,b,c,d,r,s)
    det = a*d-b*c
    if !isfinite(det) || abs(det) <= 8*eps(Float64)*max(abs(a*d),abs(b*c),1.0e-300)
        return (NaN,NaN)
    end
    return ((r*d-b*s)/det, (a*s-r*c)/det)
end

function resol_sys2x2(q::NamedTuple)
    A = q.A
    B = q.B
    size(A) == (2,2) && length(B) == 2 ||
        throw(ArgumentError("a 2 by 2 matrix and two-element right hand side are required"))
    all(isfinite,A) && all(isfinite,B) || throw(ArgumentError("nonfinite linear system"))
    u,v = _solve2(A[1,1],A[1,2],A[2,1],A[2,2],B[1],B[2])
    return (converged=isfinite(u) && isfinite(v), X=[u,v])
end

function _fractions(w)
    if w >= 0
        r = exp(-w)
        return [1/(1+r),r/(1+r)]
    else
        r = exp(w)
        return [r/(1+r),1/(1+r)]
    end
end

function _bubble_failure(reason)
    return (converged=false, reason=reason, P_Pa=NaN,
            y_vapor=[NaN,NaN], rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN, iterations=0, residual=Inf)
end

function _vle_trial(c,T,x,pl,branch,v,w,pure)
    isfinite(v) && isfinite(w) && -700 < v < 700 && abs(w) < 700 || return nothing
    y = pure == 0 ? _fractions(w) : copy(x)
    rv = exp(v)
    pv = _prepare(c,T,y)
    ev = rv*pv.v
    0 < ev < ETA_MAX || return nothing
    zv = _z(pv,ev)
    zv > 0 && _slope(pv,ev) > 0 || return nothing
    P = rv*c.rp*T*zv
    el = _invert_branch(pl,P,branch)
    isfinite(el) && el > 0 && _slope(pl,el) > 0 || return nothing
    rl = el/pl.v
    rl > rv*(1+1.0e-7) || return nothing
    zl = _z(pl,el)
    zl > 0 || return nothing
    mul = _chemical(c,T,x,rl,_helm(pl,el),zl)
    muv = _chemical(c,T,y,rv,_helm(pv,ev),zv)
    f(i) = log(x[i]) - log(y[i]) + log(rl/rv) + mul[i] - muv[i]
    if pure == 0
        f1,f2 = f(1),f(2)
    else
        f1,f2 = f(pure),0.0
    end
    all(isfinite,(f1,f2,P)) || return nothing
    return (f1=f1, f2=f2, err=max(abs(f1),abs(f2)), P=P,
            y=y, rl=rl, rv=rv, el=el, ev=ev)
end

function _vle_column(fun,v,w,r,j)
    h = 2.0e-5
    for k in 1:8
        dv = j == 1 ? h : 0.0
        dw = j == 2 ? h : 0.0
        a = fun(v-dv,w-dw)
        b = fun(v+dv,w+dw)
        if a !== nothing && b !== nothing
            return ((b.f1-a.f1)/(2*h),(b.f2-a.f2)/(2*h))
        elseif a !== nothing
            return ((r.f1-a.f1)/h,(r.f2-a.f2)/h)
        elseif b !== nothing
            return ((b.f1-r.f1)/h,(b.f2-r.f2)/h)
        end
        h /= 4
    end
    return (NaN,NaN)
end

function _valid_bubble(c,T,x,pl,r)
    pv = _prepare(c,T,r.y)
    branches = _segments(pv)
    isempty(branches) && return false
    # Reject convergence to two liquid-like roots or the trivial same state.
    r.ev <= first(branches)[2] + 1.0e-9 || return false
    r.rl > r.rv*(1+1.0e-5) || return false
    abs(_pressure_eta(pl,r.el)-r.P) <= max(1.0e-5,2.0e-8*r.P) || return false
    return r.err <= 2.0e-8
end

function _bubble_newton(c,T,x,pl,branch,v,w,pure)
    fun = (a,b) -> _vle_trial(c,T,x,pl,branch,a,b,pure)
    r = fun(v,w)
    r === nothing && return nothing
    for iteration in 1:70
        if r.err < 2.0e-9
            _valid_bubble(c,T,x,pl,r) || return nothing
            return (converged=true, P_Pa=r.P, y_vapor=r.y,
                    rho_liquid_mol_m3=r.rl, rho_vapor_mol_m3=r.rv,
                    iterations=iteration, residual=r.err)
        end
        a,c1 = _vle_column(fun,v,w,r,1)
        if pure == 0
            b,d = _vle_column(fun,v,w,r,2)
            dv,dw = _solve2(a,b,c1,d,-r.f1,-r.f2)
        else
            dv,dw = -r.f1/a,0.0
        end
        isfinite(dv) && isfinite(dw) || return nothing
        scale = max(1.0,abs(dv)/1.5,abs(dw)/5.0)
        dv /= scale
        dw /= scale
        accepted = false
        factor = 1.0
        for k in 1:28
            vn,wn = v + factor*dv, w + factor*dw
            rn = fun(vn,wn)
            if rn !== nothing && rn.err < r.err
                v,w,r = vn,wn,rn
                accepted = true
                break
            end
            factor *= 0.5
        end
        if !accepted
            if r.err < 2.0e-8 && _valid_bubble(c,T,x,pl,r)
                return (converged=true,P_Pa=r.P,y_vapor=r.y,
                        rho_liquid_mol_m3=r.rl,rho_vapor_mol_m3=r.rv,
                        iterations=iteration,residual=r.err)
            end
            return nothing
        end
    end
    return nothing
end

function _bubble(c,T,x; initial=nothing)
    length(x) == 2 || throw(ArgumentError("bubble calculation requires two components"))
    pl = _prepare(c,T,x)
    branches = _segments(pl)
    isempty(branches) && return _bubble_failure("no increasing liquid branch")
    branch = last(branches)
    pure = x[1] == 0 ? 2 : (x[2] == 0 ? 1 : 0)
    if initial !== nothing && initial.converged
        y0 = initial.y_vapor
        w0 = pure == 0 ? log(y0[1]/y0[2]) : 0.0
        ans = _bubble_newton(c,T,x,pl,branch,log(initial.rho_vapor_mol_m3),w0,pure)
        ans !== nothing && return ans
    end

    pmin = max(0.0,_pressure_eta(pl,branch[1]))
    pmax = _pressure_eta(pl,branch[2])
    pmax > pmin || return _bubble_failure("no positive liquid pressure interval")
    # Initial liquid fugacities at low pressure supply an ideal-vapor seed.
    # For a single increasing branch use a range of trial liquid densities.
    trial_eta = Float64[]
    if branch[1] > 0
        seedP = pmin + max(1.0e-7,1.0e-8*(pl.rp*T/pl.v))
        seedP = min(seedP, pmin+0.01*(pmax-pmin))
        e0 = _invert_branch(pl,seedP,branch)
        isfinite(e0) && push!(trial_eta,e0)
        for frac in (0.015,0.06,0.15)
            push!(trial_eta,branch[1]+frac*(branch[2]-branch[1]))
        end
    else
        append!(trial_eta,[0.30,0.20,0.40,0.12,0.48])
    end

    for el in trial_eta
        rl = el/pl.v
        zl = _z(pl,el)
        mul = _chemical(c,T,x,rl,_helm(pl,el),zl)
        # The combination rho_L*x_i*exp(mu_i^res/kT) is f_i/(RT).
        if pure == 0
            l1 = log(x[1]) + log(rl) + mul[1]
            l2 = log(x[2]) + log(rl) + mul[2]
            wbase = l1-l2
            high = max(l1,l2)
            videal = high + log(exp(l1-high)+exp(l2-high))
        else
            wbase = 0.0
            videal = log(rl)+mul[pure]
        end
        isfinite(videal) && isfinite(wbase) || continue
        abs(wbase) < 690 || continue
        offsets = pure == 0 ? (0.0,1.5,-1.5,3.0,-3.0) : (0.0,)
        for offset in offsets
            w = wbase + offset
            y = pure == 0 ? _fractions(w) : x
            pv = _prepare(c,T,y)
            vb = _segments(pv)
            isempty(vb) && continue
            vbranch = first(vb)
            top = min(pmax,_pressure_eta(pv,vbranch[2]))
            top > pmin || continue
            low = max(pmin,0.0)
            pguess = exp(clamp(videal,-690.0,690.0))*c.rp*T
            for pressure in (clamp(pguess,low+1.0e-6*(top-low),low+0.95*(top-low)),
                             low+0.35*(top-low),low+0.85*(top-low),
                             low+0.05*(top-low))
                ev = _invert_branch(pv,pressure,vbranch)
                isfinite(ev) && ev > 0 || continue
                ans = _bubble_newton(c,T,x,pl,branch,log(ev/pv.v),w,pure)
                ans !== nothing && return ans
            end
        end
    end
    return _bubble_failure("no distinct liquid-vapor solution found")
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    T = _positive(T_K,"T_K")
    c = _model(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    length(c.m) == 2 || throw(ArgumentError("binary parameters required"))
    x = _composition(x_liquid,2)
    return _bubble(c,T,x)
end