# Locate spinodals once per isotherm, then invert pressure separately
# on each mechanically stable interval.

function _spinodal(c, lo, hi, slo)
    for iteration in 1:75
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && return mid
        s = _slope(c, mid)
        isfinite(s) || throw(ErrorException("nonfinite pressure derivative"))
        s == 0.0 && return mid
        if (s > 0.0) == (slo > 0.0)
            lo = mid
            slo = s
        else
            hi = mid
        end
    end
    return lo + 0.5 * (hi - lo)
end

# Refine shallow local minima to resolve closely spaced spinodals
# near the critical point.
function _slope_minimum(c, a, b)
    for iteration in 1:48
        p = a + (b - a) / 3.0
        q = b - (b - a) / 3.0
        if _slope(c, p) < _slope(c, q)
            b = q
        else
            a = p
        end
    end
    return 0.5 * (a + b)
end

function _branches(c)
    nodes = Float64[0.0]
    for j in -15:-7
        push!(nodes, 10.0^j)
    end
    for j in 1:512
        push!(nodes, ETA_MAX * (j / 512.0)^2)
    end
    slopes = [_slope(c, e) for e in nodes]
    all(isfinite, slopes) ||
        throw(ErrorException("nonfinite isotherm derivative"))
    extra = Float64[]
    for j in 2:(length(nodes)-1)
        if 0.0 <= slopes[j] < 0.02 &&
           slopes[j] <= slopes[j-1] && slopes[j] <= slopes[j+1]
            p = _slope_minimum(c, nodes[j-1], nodes[j+1])
            _slope(c, p) < 0.0 && push!(extra, p)
        end
    end
    if !isempty(extra)
        append!(nodes, extra)
        sort!(nodes)
        slopes = [_slope(c, e) for e in nodes]
    end

    result = Tuple{Float64,Float64}[]
    left = 0.0
    for j in 2:length(nodes)
        prev = slopes[j-1]
        curr = slopes[j]
        if (prev > 0.0) != (curr > 0.0)
            boundary = _spinodal(c, nodes[j-1], nodes[j], prev)
            if prev > 0.0
                boundary > left && push!(result, (left, boundary))
            else
                left = boundary
            end
        end
    end
    if slopes[end] > 0.0 && ETA_MAX > left
        push!(result, (left, ETA_MAX))
    end
    isempty(result) && throw(ErrorException("no mechanically stable density interval"))
    return result
end

# Invert the dimensionless pressure eta*Z on an increasing branch.
# Returns NaN when the target is outside that branch.
function _invert(c, target, lo, hi)
    flo = _reduced_pressure(c, lo) - target
    fhi = _reduced_pressure(c, hi) - target
    (isfinite(flo) && isfinite(fhi)) || return NaN
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    (flo < 0.0 && fhi > 0.0) || return NaN

    if lo == 0.0 && target > 0.0 && 2.0 * target < hi
        trial = 2.0 * target
        ft = _reduced_pressure(c, trial) - target
        if ft >= 0.0
            hi = trial
            fhi = ft
        end
    end
    for iteration in 1:110
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && break
        fm = _reduced_pressure(c, mid) - target
        isfinite(fm) || return NaN
        fm == 0.0 && return mid
        if fm < 0.0
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return abs(flo) < abs(fhi) ? lo : hi
end

function _density_roots(c, target, branches)
    roots = Float64[]
    for (lo, hi) in branches
        eta = _invert(c, target, lo, hi)
        if isfinite(eta) && eta > 0.0 && _slope(c, eta) >= -1.0e-9
            residual = abs(_reduced_pressure(c, eta) - target)
            if residual <= 2.0e-9 * target + 5.0e-13 * eta
                if isempty(roots) || abs(eta - roots[end]) > 1.0e-12 * eta
                    push!(roots, eta)
                end
            end
        end
    end
    return roots
end

function _select_density(c, T, P, phase)
    target = (P / (R * T)) * c.b
    isfinite(target) && target > 0.0 ||
        throw(ErrorException("pressure is outside the numerical range"))
    roots = _density_roots(c, target, _branches(c))
    isempty(roots) &&
        throw(ErrorException("no admissible density root for the specified pressure"))
    phase == "vapor" && return roots[1]
    phase == "liquid" && return roots[end]

    # At common T, P and composition, minimize the residual Gibbs energy.
    best = roots[1]
    z = target / best
    gbest = _alpha(c, best) + z - 1.0 - log(z)
    for eta in roots
        z = target / eta
        g = _alpha(c, eta) + z - 1.0 - log(z)
        if g < gbest
            best = eta
            gbest = g
        end
    end
    return best
end