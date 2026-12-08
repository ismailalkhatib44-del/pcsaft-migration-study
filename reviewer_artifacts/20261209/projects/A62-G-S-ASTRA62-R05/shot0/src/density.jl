# A branch is an interval of increasing pressure bounded by spinodals
# or the physical packing limits. Pressures here are dimensionless.
struct Branch
    lo::Float64
    hi::Float64
    pmin::Float64
    pmax::Float64
end

@inline _slope(c,e) = _mechanics(c,e).slope

function _turning_point(c, lo, hi)
    negative = _slope(c,lo) < 0.0
    for _ in 1:64
        mid = 0.5*(lo+hi)
        (mid == lo || mid == hi) && break
        if (_slope(c,mid) < 0.0) == negative
            lo = mid
        else
            hi = mid
        end
    end
    return 0.5*(lo+hi)
end

# Refine a sampled local minimum of dP/drho. Near the critical
# temperature both spinodals may lie between adjacent grid points.
function _slope_minimum(c, lo, hi)
    for _ in 1:38
        u = lo+(hi-lo)/3.0
        v = hi-(hi-lo)/3.0
        if _slope(c,u) < _slope(c,v)
            hi = v
        else
            lo = u
        end
    end
    e = 0.5*(lo+hi)
    return e, _slope(c,e)
end

function _branches(c)
    cuts = Float64[0.0]
    e0 = 0.0
    e1 = 0.0
    s0 = 1.0
    s1 = 1.0
    ngrid = 160
    for i in 1:ngrid
        e2 = ETA_MAX*(i/ngrid)^2
        s2 = _slope(c,e2)
        isfinite(s2) || throw(DomainError(e2, "nonfinite EOS derivative"))
        if (s1 < 0.0) != (s2 < 0.0)
            push!(cuts,_turning_point(c,e1,e2))
        elseif i >= 2 && s0 >= 0.0 && s1 >= 0.0 && s2 >= 0.0 &&
               s1 < s0 && s1 <= s2
            em, sm = _slope_minimum(c,e0,e2)
            if sm < 0.0
                push!(cuts,_turning_point(c,e0,em))
                push!(cuts,_turning_point(c,em,e2))
            end
        end
        e0, e1 = e1, e2
        s0, s1 = s1, s2
    end
    push!(cuts,ETA_MAX)
    result = Branch[]
    for i in 1:2:(length(cuts)-1)
        lo, hi = cuts[i], cuts[i+1]
        p0 = _mechanics(c,lo).p
        p1 = _mechanics(c,hi).p
        if hi > lo && p1 > p0
            push!(result,Branch(lo,hi,p0,p1))
        end
    end
    return result
end

# Bracketed Newton iteration. A successful result must close the
# pressure equation, including when a step becomes too small to resolve.
function _root(c, br::Branch, target::Float64)
    if !(isfinite(target) && target > 0.0 &&
         br.pmin <= target <= br.pmax)
        return NaN
    end
    target == br.pmin && return br.lo
    target == br.pmax && return br.hi
    lo, hi = br.lo, br.hi
    e = lo == 0.0 ? min(target,0.9*hi) : hi
    best = e
    besterr = Inf
    for _ in 1:100
        q = _mechanics(c,e)
        residual = q.p-target
        err = abs(residual)
        if err < besterr
            besterr = err
            best = e
        end
        err <= 2.0e-14*target && return e
        if residual > 0.0
            hi = e
        elseif residual < 0.0
            lo = e
        else
            break
        end

        enew = q.slope > 0.0 ? e-residual/q.slope : NaN
        if !(lo < enew < hi)
            enew = 0.5*(lo+hi)
        end
        if enew == e || enew == lo || enew == hi
            break
        end
        e = enew
    end

    # The second tolerance accounts for cancellation of large attractive
    # and repulsive pressures in a low-pressure liquid.
    if besterr <= max(2.0e-9*target, 2.0e-14*best)
        return best
    end
    return NaN
end

function _select_root(c, target, phase)
    branches = _branches(c)
    selected = NaN
    bestg = Inf
    for br in branches
        e = _root(c,br,target)
        isfinite(e) && e > 0.0 || continue
        if phase == "vapor"
            return e
        elseif phase == "liquid"
            selected = e
        else
            a = _mechanics(c,e).a
            z = target/e
            g = a+(z-1.0)-log(z)
            if g < bestg
                bestg = g
                selected = e
            end
        end
    end
    isfinite(selected) ||
        throw(ErrorException("no converged positive-compressibility density root within the packing range"))
    return selected
end