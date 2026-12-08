# Isotherm inversion on intervals of positive isothermal stiffness.
# A complex perturbation is used only in the analytic pressure expression.
@inline function _slope(c,e)
    return imag(_pressure(c,complex(e,CS_STEP)))/CS_STEP
end

function _turning_point(c,a,b)
    fa = _slope(c,a)
    fa == 0 && return a
    for iteration in 1:62
        mid = (a+b)/2
        (mid == a || mid == b) && return mid
        fm = _slope(c,mid)
        fm == 0 && return mid
        if signbit(fa) == signbit(fm)
            a = mid
            fa = fm
        else
            b = mid
        end
    end
    return (a+b)/2
end

# Refine a sampled local minimum or maximum of dP/deta. This avoids
# missing a narrow spinodal pair near the critical temperature.
function _slope_extremum(c,a,b,signfactor)
    for iteration in 1:42
        l = a+(b-a)/3
        r = b-(b-a)/3
        if signfactor*_slope(c,l) < signfactor*_slope(c,r)
            b = r
        else
            a = l
        end
    end
    return (a+b)/2
end

function _intervals(c)
    n = 112
    grid = [ETA_MAX*(i/n)^2 for i in 0:n]
    slopes = [_slope(c,t) for t in grid]
    all(isfinite,slopes) || throw(ErrorException("nonfinite isotherm slope"))
    turns = Float64[]
    for j in 1:n
        if slopes[j] == 0
            push!(turns,grid[j])
        elseif signbit(slopes[j]) != signbit(slopes[j+1])
            push!(turns,_turning_point(c,grid[j],grid[j+1]))
        end
    end
    for j in 2:n
        a,b,d = slopes[j-1],slopes[j],slopes[j+1]
        if (0 < b < min(a,d)) || (0 > b > max(a,d))
            factor = b > 0 ? 1.0 : -1.0
            t = _slope_extremum(c,grid[j-1],grid[j+1],factor)
            if factor*_slope(c,t) < 0
                push!(turns,_turning_point(c,grid[j-1],t))
                push!(turns,_turning_point(c,t,grid[j+1]))
            end
        end
    end
    sort!(turns)
    bounds = [0.0]
    for t in turns
        if t > bounds[end]+1e-13 && t < ETA_MAX-1e-13
            push!(bounds,t)
        end
    end
    push!(bounds,ETA_MAX)
    spans = Tuple{Float64,Float64}[]
    for j in 1:length(bounds)-1
        lo,hi = bounds[j],bounds[j+1]
        _slope(c,(lo+hi)/2) > 0 && push!(spans,(lo,hi))
    end
    return spans
end

# Safeguarded Newton iteration. A NaN is an internal missing-branch marker.
function _root(c,span,P)
    lo,hi = span
    flo = _pressure(c,lo)-P
    fhi = _pressure(c,hi)-P
    if !isfinite(flo) || !isfinite(fhi) || flo > 0 || fhi < 0
        return NaN
    end
    flo == 0 && return lo
    fhi == 0 && return hi
    e = lo == 0 ? min(P/c.pscale,0.9*hi) : (lo+hi)/2
    if !(lo < e < hi)
        e = (lo+hi)/2
    end
    best = e
    besterr = Inf
    for iteration in 1:100
        f = _pressure(c,e)-P
        isfinite(f) || return NaN
        if abs(f) < besterr
            besterr = abs(f)
            best = e
        end
        abs(f) <= 2e-13*P && return e
        if f > 0
            hi = e
        else
            lo = e
        end
        mid = (lo+hi)/2
        if mid == lo || mid == hi
            break
        end
        slope = _slope(c,e)
        candidate = e-f/slope
        if !isfinite(candidate) || !(lo < candidate < hi) || candidate == e
            candidate = mid
        end
        e = candidate
    end
    # Dense cold liquids may have roundoff from cancellation of large
    # repulsive and attractive pressure contributions.
    floorerr = 256*eps(Float64)*max(abs(c.pscale*best),P)
    return besterr <= max(2e-9*P,floorerr) ? best : NaN
end

function _roots(c,P)
    roots = Float64[]
    for span in _intervals(c)
        e = _root(c,span,P)
        if isfinite(e) && e > 0 && _z(c,e) > 0
            push!(roots,e)
        end
    end
    return roots
end

function _select(c,P,phase)
    rr = _roots(c,P)
    isempty(rr) && throw(ErrorException("no admissible positive-stiffness density root"))
    phase == :liquid && return last(rr)
    phase == :vapor && return first(rr)
    phase == :stable || throw(ArgumentError("unknown phase"))
    # Minimum homogeneous molar Gibbs energy at fixed T, P and composition.
    gs = map(rr) do e
        z = _z(c,e)
        _ares(c,e)+z-1-log(z)
    end
    return rr[argmin(gs)]
end

function _atpressure(T,P,x,p,phase)
    c = _prepare(T,x,p)
    e = _select(c,P,phase)
    result = _state(c,e)
    return merge(result,(pressure_residual_Pa=result.P_Pa-P,))
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Compute a homogeneous state. Liquid and vapor select the outer density
roots. Stable selects the admissible root of lowest molar Gibbs energy.
"""
function evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,
                        molar_mass_g_mol,kij,phase)
    T = _positive(T_K,"T_K")
    P = _positive(P_Pa,"P_Pa")
    p = _parameters(m,sigma_A,epsilon_K,molar_mass_g_mol,kij,SI)
    xx = _composition(x,length(p.m))
    ph = _phase(phase)
    return _atpressure(T,P,xx,p,ph)
end

# Temperature inversion uses the actual target pressure residual and
# reconstructs temperature-dependent interactions at each evaluation.
function _temperature_root(P,rho,x,p)
    function residual(T)
        c = _prepare(T,x,p)
        e = rho*c.scale
        if !(0 < e <= ETA_MAX)
            return NaN
        end
        return _pressure(c,e)-P
    end
    t0 = 273.0
    f0 = residual(t0)
    # A mass density above the allowed packing limit at 273 K may
    # become admissible as the segment diameter decreases.
    for i in 1:80
        isfinite(f0) && break
        t0 *= 1.2
        f0 = residual(t0)
    end
    isfinite(f0) || throw(ErrorException("no admissible temperature seed"))
    abs(f0) <= 1e-12*P && return t0
    lo,hi = t0,t0
    fl,fh = f0,f0
    if f0 > 0
        for i in 1:160
            trial = lo*0.85
            f = residual(trial)
            if !isfinite(f)
                # Locate the low-temperature packing boundary.
                left,right = trial,lo
                for j in 1:55
                    mid = (left+right)/2
                    if isfinite(residual(mid))
                        right = mid
                    else
                        left = mid
                    end
                end
                lo = right
                fl = residual(lo)
                break
            end
            hi,fh = lo,fl
            lo,fl = trial,f
            fl <= 0 && break
        end
    else
        for i in 1:160
            lo,fl = hi,fh
            hi *= 1.2
            fh = residual(hi)
            isfinite(fh) || break
            fh >= 0 && break
        end
    end
    isfinite(fl) && isfinite(fh) && fl <= 0 <= fh ||
        throw(ErrorException("could not bracket a positive temperature root"))
    best = abs(fl) < abs(fh) ? lo : hi
    err = min(abs(fl),abs(fh))
    for i in 1:100
        t = (lo+hi)/2
        (t == lo || t == hi) && break
        f = residual(t)
        isfinite(f) || throw(ErrorException("invalid temperature iterate"))
        if abs(f) < err
            best,err = t,abs(f)
        end
        abs(f) <= 1e-12*P && return t
        if f > 0
            hi = t
        else
            lo = t
        end
    end
    err <= max(1e-8*P,1e-5) ||
        throw(ErrorException("temperature inversion did not converge"))
    return best
end