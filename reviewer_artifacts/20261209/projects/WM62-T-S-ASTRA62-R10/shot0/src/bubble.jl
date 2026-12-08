function _linear2(a,b,c,d,r,s)
    det = a*d-b*c
    scale = abs(a*d)+abs(b*c)
    isfinite(det) && abs(det)>8*eps(Float64)*scale ||
        throw(ArgumentError("singular or numerically singular 2 by 2 system"))
    return ((r*d-b*s)/det,(a*s-c*r)/det)
end

function resol_sys2x2(q::NamedTuple)
    A = q.A
    size(A)==(2,2) || throw(DimensionMismatch("A must be 2 by 2"))
    B = _vec(q.B,"B")
    length(B)==2 || throw(DimensionMismatch("B must have length two"))
    all(isfinite,A) || throw(ArgumentError("A must be finite"))
    a,b = _linear2(Float64(A[1,1]),Float64(A[1,2]),
                   Float64(A[2,1]),Float64(A[2,2]),B[1],B[2])
    return (converged=true,X=[a,b])
end

# u is the logarithm of the vapor/liquid odds ratio. The two
# branches of this expression avoid overflow and loss of a trace species.
function _vapor_x(x,u)
    if x[1]==0 || x[2]==0
        return copy(x)
    end
    v = log(x[1])-log(x[2])+u
    if v>=0
        b = exp(-v)
        return [1/(1+b),b/(1+b)]
    else
        a = exp(v)
        return [a/(1+a),1/(1+a)]
    end
end

function _odds(x,y)
    if minimum(x)==0
        return 0.0
    end
    return log(y[1])-log(y[2])-log(x[1])+log(x[2])
end

# Use vapor density and vapor composition as independent variables.
# Pressure equality is enforced by a bracketed liquid inversion.
# ln(rho_i) + mu_i^res/(kT) is equal in the two phases at equilibrium.
function _bubble_trial(c,p,interval,w,u)
    isfinite(w) && isfinite(u) && -700<w<700 && abs(u)<650 || return nothing
    rv = exp(w)
    y = _vapor_x(p.x,u)
    cv = _prepare(c.T,y,p,c.units)
    tv = rv*cv.vol
    0<tv<ETA_MAX || return nothing
    _slope(cv,tv)>0 || return nothing
    zv = _Z(cv,tv)
    isfinite(zv) && zv>0 || return nothing
    P = c.units.Rp*c.T*rv*zv
    tl = _eta_for(c,P,interval)
    isfinite(tl) && tl>0 || return nothing
    rl = tl/c.vol
    rl>rv*(1+1.0e-6) || return nothing
    _slope(c,tl)>0 || return nothing
    zl = P/(c.units.Rp*c.T*rl)
    ml,_ = _chemical(c,p,rl,zl)
    mv,_ = _chemical(cv,p,rv,zv)
    lr = log(rl/rv)
    if minimum(p.x)==0
        i = p.x[1]>0 ? 1 : 2
        f1 = lr+ml[i]-mv[i]
        f2 = 0.0
    else
        minimum(y)>0 || return nothing
        f1 = lr+log(p.x[1])-log(y[1])+ml[1]-mv[1]
        f2 = lr+log(p.x[2])-log(y[2])+ml[2]-mv[2]
    end
    isfinite(f1) && isfinite(f2) || return nothing
    return (f1=f1,f2=f2,err=max(abs(f1),abs(f2)),P=P,y=y,
            rl=rl,rv=rv,zl=zl,zv=zv,tl=tl,tv=tv,cv=cv)
end

function _difference(trial,base,w,u,dw,du)
    h = 2.0e-5
    for k in 1:8
        l = trial(w-h*dw,u-h*du)
        r = trial(w+h*dw,u+h*du)
        if l !== nothing && r !== nothing
            return ((r.f1-l.f1)/(2*h),(r.f2-l.f2)/(2*h))
        elseif r !== nothing
            return ((r.f1-base.f1)/h,(r.f2-base.f2)/h)
        elseif l !== nothing
            return ((base.f1-l.f1)/h,(base.f2-l.f2)/h)
        end
        h /= 5
    end
    return nothing
end

function _bubble_newton(c,p,interval,w,u)
    trial = (v,z) -> _bubble_trial(c,p,interval,v,z)
    base = trial(w,u)
    base === nothing && return nothing
    pure = minimum(p.x)==0
    for iter in 1:70
        if base.err<2.0e-9
            # Reject a dense root mistakenly followed as a vapor.
            vi = _intervals(base.cv)
            isempty(vi) && return nothing
            base.tv <= first(vi)[2]+1.0e-9 || return nothing
            abs(_pressure(c,base.rl)-base.P) <= max(1.0e-5,base.P*5.0e-8) ||
                return nothing
            return (converged=true,P_Pa=base.P,y_vapor=base.y,
                    rho_liquid_mol_m3=base.rl,rho_vapor_mol_m3=base.rv,
                    iterations=iter,residual=base.err)
        end
        cw = _difference(trial,base,w,u,1.0,0.0)
        cw === nothing && return nothing
        if pure
            abs(cw[1])>1.0e-12 || return nothing
            dw = -base.f1/cw[1]
            du = 0.0
        else
            cu = _difference(trial,base,w,u,0.0,1.0)
            cu === nothing && return nothing
            step = try
                _linear2(cw[1],cu[1],cw[2],cu[2],-base.f1,-base.f2)
            catch e
                e isa ArgumentError || rethrow()
                return nothing
            end
            dw,du = step
        end
        isfinite(dw) && isfinite(du) || return nothing
        scale = max(1.0,abs(dw)/2.5,abs(du)/5.0)
        dw /= scale
        du /= scale
        accepted = false
        step = 1.0
        for k in 1:24
            nw,nu = w+step*dw,u+step*du
            candidate = trial(nw,nu)
            if candidate !== nothing && candidate.err<base.err
                w,u,base = nw,nu,candidate
                accepted = true
                break
            end
            step /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function _vapor_seed(c,p,P,u)
    y = _vapor_x(p.x,u)
    cv = _prepare(c.T,y,p,c.units)
    iv = _intervals(cv)
    isempty(iv) && return nothing
    t = _eta_for(cv,P,first(iv))
    isfinite(t) && t>0 || return nothing
    return log(t/cv.vol)
end

function _bubble(T,p,units=SI; warm=nothing)
    length(p.x)==2 || throw(ArgumentError("a binary mixture is required"))
    c = _prepare(T,p.x,p,units)
    iv = _intervals(c)
    isempty(iv) && throw(ErrorException("no mechanically stable liquid interval"))
    interval = last(iv)
    if warm !== nothing
        ans = _bubble_newton(c,p,interval,log(warm.rho_vapor_mol_m3),
                             _odds(p.x,warm.y_vapor))
        ans !== nothing && return ans
    end

    pmin = max(0.0,_peta(c,interval[1]))
    pmax = _peta(c,interval[2])
    pmax>pmin || throw(ErrorException("no usable liquid pressure interval"))
    # At zero pressure the residual chemical potentials of the dense
    # liquid give an ideal-vapor estimate without a vapor pressure fit.
    if interval[1]>0 && pmin==0
        tl = _eta_for(c,0.0,interval)
        if isfinite(tl) && tl>0
            rl = tl/c.vol
            ml,_ = _chemical(c,p,rl,0.0)
            weights = p.x .* exp.(clamp.(ml,-650.0,650.0))
            total = sum(weights)
            if total>0 && isfinite(total)
                y = weights ./ total
                u = _odds(p.x,y)
                w = log(rl)+log(total)
                ans = _bubble_newton(c,p,interval,w,u)
                ans !== nothing && return ans
            end
        end
    end

    # Additional pressure seeds are obtained from the isotherm itself.
    # The search also covers a dense one-root liquid at compositions
    # where the vapor has a different spinodal pressure.
    pressures = Float64[]
    if length(iv)>1
        peak = _peta(c,first(iv)[2])
        if peak>pmin
            for f in (0.08,0.3,0.65,0.92,0.01,0.5)
                push!(pressures,pmin+f*(peak-pmin))
            end
        end
    end
    scale = units.Rp*T/c.vol
    if pmin>0
        for f in (1.001,1.02,1.1,1.3,1.8,2.5)
            push!(pressures,pmin*f)
        end
    end
    for f in (0.025,0.05,0.01,0.08,0.12,0.003,0.001,0.0001,0.2,0.4)
        push!(pressures,scale*f)
    end
    for P in pressures
        pmin<P<pmax || continue
        tl = _eta_for(c,P,interval)
        isfinite(tl) && tl>0 || continue
        rl = tl/c.vol
        ml,_ = _chemical(c,p,rl,P/(units.Rp*T*rl))
        u0 = minimum(p.x)==0 ? 0.0 : ml[1]-ml[2]
        seeds = minimum(p.x)==0 ? (0.0,) :
                (u0,0.5*u0,1.5*u0,0.0,2.0,-2.0,5.0,-5.0)
        for u in seeds
            w = _vapor_seed(c,p,P,u)
            w === nothing && continue
            ans = _bubble_newton(c,p,interval,w,u)
            ans !== nothing && return ans
        end
    end
    return (converged=false,P_Pa=NaN,y_vapor=[NaN,NaN],
            rho_liquid_mol_m3=NaN,rho_vapor_mol_m3=NaN,
            iterations=0,residual=Inf,
            message="no distinct liquid-vapor solution found")
end

function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = _positive(T_K,"T_K")
    p = _parameters(x_liquid,m,sigma_A,epsilon_K,kij,molar_mass_g_mol)
    return _bubble(T,p)
end