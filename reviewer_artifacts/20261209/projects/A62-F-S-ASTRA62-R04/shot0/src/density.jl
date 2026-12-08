# Density inversion is performed in packing fraction, with pressure
# scaled by b/(RT). Spinodals separate mechanically stable branches.

function _turning_point(p, a, b)
    positive = _slope(p, a) > 0
    for iteration in 1:70
        mid = (a + b) / 2
        (mid == a || mid == b) && break
        if (_slope(p, mid) > 0) == positive
            a = mid
        else
            b = mid
        end
    end
    return (a + b) / 2
end

# Resolve a narrow negative-slope pocket near a critical isotherm.
function _minimum_slope(p, a, b)
    r = 0.6180339887498949
    u = b - r * (b - a)
    v = a + r * (b - a)
    fu = _slope(p, u)
    fv = _slope(p, v)
    for iteration in 1:46
        if fu < fv
            b = v
            v = u
            fv = fu
            u = b - r * (b - a)
            fu = _slope(p, u)
        else
            a = u
            u = v
            fu = fv
            v = a + r * (b - a)
            fv = _slope(p, v)
        end
    end
    return (a + b) / 2
end

function _branches(p)
    n = 224
    grid = [MAXETA * (i / n)^2 for i in 0:n]
    slopes = [_slope(p, e) for e in grid]
    all(isfinite, slopes) ||
        error("Nonfinite PC-SAFT pressure derivative")
    turns = Float64[]
    for i in 1:n
        if (slopes[i] > 0) != (slopes[i+1] > 0)
            push!(turns, _turning_point(p, grid[i], grid[i+1]))
        end
    end
    for i in 2:n
        if 0 < slopes[i] < 0.1 &&
           slopes[i] <= slopes[i-1] && slopes[i] < slopes[i+1] &&
           slopes[i-1] > 0 && slopes[i+1] > 0
            em = _minimum_slope(p, grid[i-1], grid[i+1])
            if _slope(p, em) < 0
                push!(turns, _turning_point(p, grid[i-1], em))
                push!(turns, _turning_point(p, em, grid[i+1]))
            end
        end
    end
    sort!(turns)
    bounds = vcat(0.0, turns, MAXETA)
    result = Tuple{Float64,Float64}[]
    for i in 1:(length(bounds)-1)
        a, b = bounds[i], bounds[i+1]
        if b > a && _slope(p, (a + b) / 2) > 0
            push!(result, (a, b))
        end
    end
    isempty(result) && error("No mechanically stable density interval found")
    return result
end

# Safeguarded Newton iteration on one increasing interval.
# Return nothing when the imposed pressure lies outside that interval.
function _root(p, target, interval)
    a, b = interval
    fa = _pred(p, a) - target
    fb = _pred(p, b) - target
    if fa > 0 || fb < 0
        return nothing
    end
    fa == 0 && return a
    fb == 0 && return b
    e = a == 0.0 ? min(target, 0.9 * b) : (a + b) / 2
    best = e
    err = Inf
    for iteration in 1:110
        f = _pred(p, e) - target
        isfinite(f) || return nothing
        if abs(f) < err
            best = e
            err = abs(f)
        end
        if abs(f) <= 8.0e-15 * target
            return e
        end
        if f > 0
            b = e
        else
            a = e
        end
        mid = (a + b) / 2
        (mid == a || mid == b) && break
        slope = _slope(p, e)
        next = e - f / slope
        if !isfinite(next) || !(a < next < b) || next == e
            next = mid
        end
        e = next
    end
    if err <= max(2.0e-11 * target, 2.0e-13 * best)
        return best
    end
    return nothing
end

function _density(p, T, pressure, phase)
    target = pressure * p.b / (R * T)
    isfinite(target) && target > 0 ||
        error("Pressure is outside the representable range")
    roots = Float64[]
    for interval in _branches(p)
        e = _root(p, target, interval)
        if e !== nothing && e > 0 && _slope(p, e) >= -1.0e-10
            push!(roots, e)
        end
    end
    isempty(roots) &&
        error("No converged density root in the physical packing range")
    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    # At common T,P,x the ideal-gas Gibbs term is the same for all roots.
    best = first(roots)
    gbest = Inf
    for e in roots
        z = target / e
        g = _helm(p, e) + z - 1 - log(z)
        if g < gbest
            best = e
            gbest = g
        end
    end
    isfinite(gbest) || error("Could not compare density roots")
    return best
end