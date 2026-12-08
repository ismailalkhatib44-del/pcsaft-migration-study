# Isothermal binary bubble equilibrium.
#
# Unknowns are u = log(rho_v) and
# q = log((y1/y2)/(x1/x2)). The common pressure is obtained from the
# vapor EOS. The liquid density is inverted on its dense branch.
# Using chemical potentials at equal pressure avoids logarithms of small
# liquid compressibility factors in the equilibrium residuals.

function _bubble_failure()
    return (P_Pa=NaN, y_vapor=[NaN,NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false)
end

# y_i is proportional to x_i exp(q delta_i1).
# Return the logarithm of the normalization as well as both fractions.
@inline function _vapor_composition(x,q)
    if x[1] == 0.0
        return (0.0,1.0), 0.0
    elseif x[2] == 0.0
        return (1.0,0.0), q
    elseif q >= 0.0
        t = x[2]*exp(-q)
        den = x[1]+t
        return (x[1]/den,t/den), q+log(den)
    else
        t = x[1]*exp(q)
        den = t+x[2]
        return (t/den,x[2]/den), log(den)
    end
end

@inline function _diffusive_factor(a, x)
    B = _slope(a)
    return 1.0 + x[1]*x[2]*(a.ss-a.rs*a.rs/B)
end

function _bubble_trial(f,T,x,cl,cxl,branch,u,q)
    (isfinite(u) && isfinite(q) && -740.0 < u < 700.0) ||
        return nothing
    y, logden = _vapor_composition(x,q)
    rv = exp(u)
    cv = _composition_model(f,T,y)
    ev = rv*cv.vol.v
    (0.0 < ev < ETA_MAX) || return nothing

    av = _derivatives(cv,rv)
    Bv = _slope(av)
    p = rv*(1.0+av.r)
    (isfinite(p) && p > 0.0 && Bv > 1.0e-12) || return nothing

    el = _root(cl,branch,p)
    el === nothing && return nothing
    rl = el/cl.vol
    (rl > rv*(1.0+1.0e-9)) || return nothing

    al = _derivatives(cxl,rl)
    Bl = _slope(al)
    Bl > 1.0e-12 || return nothing

    # F is the vapor-mole-fraction-weighted sum of the two log-fugacity
    # residuals. G is their difference. At an endpoint G determines the
    # limiting K-factor ratio without taking log of a zero mole fraction.
    F = log(rl)-u + al.v + al.r - av.v - av.r +
        (y[1]-x[1])*al.s + logden - y[1]*q
    G = al.s-av.s-q
    all(isfinite,(F,G,Bl,Bv,al.rs,av.rs,av.ss)) || return nothing

    return (F=F, G=G, norm=max(abs(F),abs(G)),
            p=p, rl=rl, rv=rv, el=el, ev=ev, y=y,
            al=al, av=av, Bl=Bl, Bv=Bv)
end

function _accepted_bubble(f,T,x,t)
    t.norm <= 3.0e-9 || return false
    t.rv < t.rl*(1.0-1.0e-5) || return false
    t.ev < t.el || return false
    _diffusive_factor(t.av,t.y) > 0.0 || return false
    _diffusive_factor(t.al,x) > 0.0 || return false

    # Eliminate solutions on an intervening mechanically stable loop.
    cv = _ordinary(f,T,t.y)
    vb = _branches(cv)
    isempty(vb) && return false
    t.ev <= first(vb).hi + 2.0e-10 || return false

    # Verify pressure closure independently at the final liquid density.
    pl = t.rl*(1.0+t.al.r)
    abs(pl-t.p) <= 2.0e-8*t.p + 5.0e-13*t.rl || return false
    return true
end

function _bubble_result(T,t)
    return (P_Pa=t.p*R*T, y_vapor=[t.y[1],t.y[2]],
            rho_liquid_mol_m3=t.rl, rho_vapor_mol_m3=t.rv,
            converged=true)
end

function _bubble_newton(f,T,x,cl,cxl,branch,u,q)
    t = _bubble_trial(f,T,x,cl,cxl,branch,u,q)
    t === nothing && return nothing

    for _ in 1:65
        if t.norm <= 2.0e-10
            return _accepted_bubble(f,T,x,t) ? _bubble_result(T,t) : nothing
        end

        # Exact Jacobian from Helmholtz derivatives and Gibbs-Duhem.
        # dp below is the reduced pressure step divided by rho_v.
        ratio = t.rv/t.rl
        tl = t.al.rs/t.Bl
        tv = t.av.rs/t.Bv
        w = t.y[1]*t.y[2]
        h = ratio*(1.0+(t.y[1]-x[1])*tl)
        D = _diffusive_factor(t.av,t.y)

        (abs(1.0-h) > 1.0e-13 && abs(D) > 1.0e-13) || return nothing

        dp = t.F/(1.0-h)
        dq = (t.G+(ratio*tl-tv)*dp)/D
        du = (dp-w*t.av.rs*dq)/t.Bv
        all(isfinite,(du,dq)) || return nothing

        scale = 1.0/max(1.0,abs(du)/2.0,abs(dq)/5.0)
        moved = false
        for _ in 1:26
            unew = u+scale*du
            qnew = q+scale*dq
            trial = _bubble_trial(f,T,x,cl,cxl,branch,unew,qnew)
            if trial !== nothing &&
                    (trial.norm < t.norm*(1.0-1.0e-4*scale) ||
                     trial.norm <= 2.0e-10)
                u = unew
                q = qnew
                t = trial
                moved = true
                break
            end
            scale *= 0.5
        end

        if !moved
            return _accepted_bubble(f,T,x,t) ? _bubble_result(T,t) : nothing
        end
    end
    return _accepted_bubble(f,T,x,t) ? _bubble_result(T,t) : nothing
end

# A fixed-pressure initialization estimates the vapor composition from
# the liquid chemical potentials, then updates it on the vapor branch.
function _pressure_seed(f,T,x,cl,cxl,branch,p,qstart)
    el = _root(cl,branch,p)
    el === nothing && return nothing
    rl = el/cl.vol
    al = _derivatives(cxl,rl)
    q = qstart === nothing ? al.s : qstart

    for _ in 1:5
        isfinite(q) || return nothing
        y, _ = _vapor_composition(x,q)
        cv = _ordinary(f,T,y)
        branches = _branches(cv)
        isempty(branches) && return nothing
        ev = _root(cv,first(branches),p)
        ev === nothing && return nothing
        rv = ev/cv.vol
        if rv < rl*(1.0-1.0e-8)
            result = _bubble_newton(f,T,x,cl,cxl,branch,log(rv),q)
            result !== nothing && return result
        end
        av = _derivatives(_composition_model(f,T,y),rv)
        qnext = al.s-av.s
        abs(qnext-q) < 1.0e-7 && break
        q = qnext
    end
    return nothing
end

# Pure saturation is also the limiting binary bubble calculation at
# either endpoint. Bracketing in log pressure accommodates small vapor
# pressures and avoids the equal-density solution.
function _pure_saturation(T,x,c,branches)
    length(branches) >= 2 || return nothing
    vapor = first(branches)
    liquid = last(branches)
    pmax = min(vapor.pmax,liquid.pmax)
    pmin = max(0.0,liquid.pmin,vapor.pmin)
    (isfinite(pmax) && pmax > pmin) || return nothing

    function residual(logp)
        p = exp(logp)
        ev = _root(c,vapor,p)
        el = _root(c,liquid,p)
        (ev === nothing || el === nothing) && return nothing
        av = _mechanical(c,ev)
        al = _mechanical(c,el)
        rv = ev/c.vol
        rl = el/c.vol
        value = log(rl)-log(rv)+al.a-av.a+p/rl-p/rv
        return (value=value,rl=rl,rv=rv,p=p)
    end

    hi = log(pmax) - 1.0e-11
    upper = residual(hi)
    upper === nothing && return nothing
    upper.value <= 0.0 || return nothing

    if pmin > 0.0
        lo = log(pmin)+1.0e-11
        lo < hi || return nothing
        lower = residual(lo)
        lower === nothing && return nothing
        lower.value >= 0.0 || return nothing
    else
        lo = hi-3.0
        lower = residual(lo)
        for _ in 1:110
            lower === nothing && return nothing
            lower.value >= 0.0 && break
            lo -= 5.0
            lo > -700.0 || return nothing
            lower = residual(lo)
        end
        lower === nothing && return nothing
        lower.value >= 0.0 || return nothing
    end

    for _ in 1:100
        mid = 0.5*(lo+hi)
        t = residual(mid)
        t === nothing && return nothing
        if abs(t.value) <= 1.0e-11 || hi-lo <= 2.0e-12
            t.rv < t.rl*(1.0-1.0e-6) || return nothing
            return (P_Pa=t.p*R*T, y_vapor=[x[1],x[2]],
                    rho_liquid_mol_m3=t.rl, rho_vapor_mol_m3=t.rv,
                    converged=true)
        end
        if t.value > 0.0
            lo = mid
        else
            hi = mid
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate isothermal binary vapor-liquid equilibrium for prescribed liquid
composition. Return converged=false if a distinct, locally stable vapor
and liquid solution cannot be established.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K,"T_K")
    f = _fluid(m,sigma_A,epsilon_K,kij)
    f.n == 2 || throw(DimensionMismatch("bubble_point requires two components"))
    x = _composition(x_liquid,2)
    _positive_pair(molar_mass_g_mol,2,"molar_mass_g_mol")

    cl = _ordinary(f,T,x)
    branches = _branches(cl)
    isempty(branches) && return _bubble_failure()
    branch = last(branches)
    branch.pmax > 0.0 || return _bubble_failure()

    identical = f.m[1] == f.m[2] && f.sigma[1] == f.sigma[2] &&
                f.epsilon[1] == f.epsilon[2] && f.k12 == 0.0
    if x[1] == 0.0 || x[2] == 0.0 || identical
        result = _pure_saturation(T,x,cl,branches)
        return result === nothing ? _bubble_failure() : result
    end

    cxl = _composition_model(f,T,x)
    base = max(0.0,branch.pmin)
    pscale = inv(cl.vol)

    # Initial ideal-vapor estimate from the liquid fugacities. No fitted
    # pure-fluid saturation-pressure correlations are needed.
    for factor in (1.0e-8,0.01,0.05,0.15,0.4,0.9)
        p = base+factor*pscale
        p < branch.pmax || continue
        el = _root(cl,branch,p)
        el === nothing && continue
        rl = el/cl.vol
        al = _derivatives(cxl,rl)
        q = al.s
        isfinite(q) || continue
        _, logden = _vapor_composition(x,q)
        u = log(rl)+al.v+al.r+logden-x[1]*q
        for offset in (0.0,-0.5,-1.5)
            result = _bubble_newton(f,T,x,cl,cxl,branch,u+offset,q)
            result !== nothing && return result
        end
    end

    # Continue from several pressure scales for mixtures containing a
    # supercritical component or having a narrow liquid branch.
    for factor in (1.0e-6,1.0e-4,0.001,0.005,0.015,0.03,0.06,
                   0.1,0.16,0.25,0.4,0.65,1.0,1.6,2.5,4.0)
        p = base+factor*pscale
        p < branch.pmax || continue
        result = _pressure_seed(f,T,x,cl,cxl,branch,p,nothing)
        result !== nothing && return result
    end

    # Additional composition starts cover highly asymmetric mixtures,
    # with equivalent treatment of either component ordering.
    for factor in (0.001,0.01,0.04,0.1,0.25,0.6,1.2)
        p = base+factor*pscale
        p < branch.pmax || continue
        for q in (2.0,-2.0,5.0,-5.0,10.0,-10.0)
            result = _pressure_seed(f,T,x,cl,cxl,branch,p,q)
            result !== nothing && return result
        end
    end
    return _bubble_failure()
end