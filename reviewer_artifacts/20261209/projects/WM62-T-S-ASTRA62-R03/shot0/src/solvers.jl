# Locate positive-slope intervals before solving P(rho)=Ptarget.
# This separates metastable branches without relying on a Newton initial guess.

function _turning(c,l,r)
    positive = _slope(c,l) > 0
    for k in 1:62
        mid = (l+r)/2
        if (_slope(c,mid)>0) == positive
            l = mid
        else
            r = mid
        end
        r-l <= 4eps(Float64)*max(1.0,r) && break
    end
    return (l+r)/2
end

function _slope_minimum(c,l,r)
    for k in 1:40
        a = (2*l+r)/3
        b = (l+2*r)/3
        if _slope(c,a) < _slope(c,b)
            r = b
        else
            l = a
        end
    end
    return (l+r)/2
end

function _branches(c)
    # Quadratic mesh gives extra resolution at small packing fractions.
    N = 192
    grid = [MAXETA*(i/N)^2 for i in 0:N]
    slopes = [_slope(c,h) for h in grid]
    all(isfinite,slopes) || throw(ErrorException("invalid isotherm"))
    turns = Float64[]
    for i in 1:N
        if (slopes[i]>0) != (slopes[i+1]>0)
            push!(turns,_turning(c,grid[i],grid[i+1]))
        end
    end
    # A narrow unstable interval near a critical point can fit between nodes.
    for i in 2:N
        if 0 < slopes[i] < 0.05 && slopes[i] <= slopes[i-1] &&
           slopes[i] <= slopes[i+1] && slopes[i-1]>0 && slopes[i+1]>0
            mid = _slope_minimum(c,grid[i-1],grid[i+1])
            if _slope(c,mid) < 0
                push!(turns,_turning(c,grid[i-1],mid))
                push!(turns,_turning(c,mid,grid[i+1]))
            end
        end
    end
    sort!(turns)
    bounds = Float64[0.0]
    for t in turns
        t-bounds[end] > 1e-12 && push!(bounds,t)
    end
    push!(bounds,MAXETA)
    out = Tuple{Float64,Float64}[]
    for i in 1:length(bounds)-1
        l,r = bounds[i],bounds[i+1]
        _slope(c,(l+r)/2)>0 && push!(out,(l,r))
    end
    return out
end

function _root(c,P,interval)
    l,r = interval
    target = P*c.fac/c.rt
    fl = _reducedP(c,l)-target
    fr = _reducedP(c,r)-target
    fl <= 0 && fr >= 0 || return nothing
    fl == 0 && return l
    fr == 0 && return r
    h = l == 0 && 0 < target < r ? target : (l+r)/2
    best = h
    err = Inf
    for k in 1:100
        f = _reducedP(c,h)-target
        if abs(f) < err
            best,err = h,abs(f)
        end
        if abs(f) <= 2e-13*abs(target)+4eps(Float64)*h
            return h
        end
        if f > 0
            r = h
        else
            l = h
        end
        if r-l <= 3eps(Float64)*max(abs(h),1e-300)
            break
        end
        d = _slope(c,h)
        trial = h-f/d
        if !(l < trial < r) || !isfinite(trial) || trial == h
            trial = (l+r)/2
        end
        h = trial
    end
    return err <= 2e-10*abs(target)+1e-14*best ? best : nothing
end

function _density(c,P,phase; branches=_branches(c))
    roots = Float64[]
    for interval in branches
        h = _root(c,P,interval)
        if h !== nothing && h > 0 && _z(c,h)>0 && _slope(c,h)>0
            push!(roots,h)
        end
    end
    isempty(roots) && throw(ErrorException("no positive mechanically stable density root"))
    if phase == :liquid
        h = last(roots)
    elseif phase == :vapor
        h = first(roots)
    else
        gibbs = [_a(c,t)+_z(c,t)-1-log(_z(c,t)) for t in roots]
        h = roots[argmin(gibbs)]
    end
    rel = abs(_pressure(c,h)-P)/P
    rel <= 2e-7 || throw(ErrorException("density root failed pressure residual check"))
    return (n=h/c.fac,eta=h,root_count=length(roots),relative_error=rel)
end

function _pt(T,P,x,p,phase)
    c = _model(T,x,p)
    root = _density(c,P,phase)
    s = _point(T,root.n,x,p,c)
    s.Z > 0 || throw(ErrorException("nonpositive compressibility factor at root"))
    return merge(s,(root_count=root.root_count,relative_pressure_error=root.relative_error))
end

function evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)
    T = _positive(T_K,"T_K")
    P = _positive(P_Pa,"P_Pa")
    p = _explicit(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    xx = _composition(x,length(p.m))
    f = _phase(phase)
    s = _pt(T,P,xx,p,f)
    cal = _caloric(T,s.rho_mol_m3,xx,p,s)
    return merge(s,cal,(converged=true,T_K=T,phase=String(f)))
end

function _temperature(P,n,x,p)
    function residual(T)
        c = _model(T,x,p)
        h = n*c.fac
        0 < h <= MAXETA || return NaN
        return n*c.rt*_z(c,h)-P
    end
    # Bracket temperature on a logarithmic grid centered on Titan's 273 K
    # starting point. Select the crossing nearest that starting point.
    t0 = 273.0
    f0 = residual(t0)
    isfinite(f0) && abs(f0) <= 1e-11*P && return t0
    left,right = t0,t0
    fl,fr = f0,f0
    bracket = nothing
    for k in 1:180
        lo,hi = left/1.12,right*1.12
        flo,fhi = residual(lo),residual(hi)
        if isfinite(flo) && isfinite(fl) && (flo == 0 || signbit(flo) != signbit(fl))
            bracket = (lo,left,flo,fl)
            break
        end
        if isfinite(fhi) && isfinite(fr) && (fhi == 0 || signbit(fr) != signbit(fhi))
            bracket = (right,hi,fr,fhi)
            break
        end
        left,right,fl,fr = lo,hi,flo,fhi
    end
    bracket === nothing && throw(ErrorException("temperature root could not be bracketed"))
    l,r,fl,fr = bracket
    fl == 0 && return l
    fr == 0 && return r
    best = abs(fl) < abs(fr) ? l : r
    err = min(abs(fl),abs(fr))
    for k in 1:110
        mid = (l+r)/2
        f = residual(mid)
        isfinite(f) || throw(ErrorException("temperature solve left physical domain"))
        if abs(f) < err
            best,err = mid,abs(f)
        end
        abs(f) <= 1e-11*P && return mid
        if signbit(f) == signbit(fl)
            l,fl = mid,f
        else
            r,fr = mid,f
        end
        r-l <= 4eps(Float64)*mid && break
    end
    err <= 2e-7*P || throw(ErrorException("temperature inversion failed pressure check"))
    return best
end