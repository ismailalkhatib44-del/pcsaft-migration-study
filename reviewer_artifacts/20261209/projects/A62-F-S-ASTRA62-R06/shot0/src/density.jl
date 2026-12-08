# Density inversion is carried out in packing fraction. The reduced
# pressure is P*scale/(R*T) = eta*Z. Its derivative is (dP/drho)/(R*T).

function _turning_point(s, lo, hi)
    left = _slope(s, lo)
    right = _slope(s, hi)
    left == 0 && return lo
    right == 0 && return hi
    for iter in 1:75
        mid = (lo + hi) / 2
        (mid == lo || mid == hi) && break
        value = _slope(s, mid)
        value == 0 && return mid
        if signbit(value) == signbit(left)
            lo = mid
            left = value
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

# Refine a sampled local extremum of the pressure derivative. This
# catches a narrow negative-slope interval near a critical temperature.
function _slope_extremum(s, lo, hi, direction)
    for iter in 1:40
        a = (2 * lo + hi) / 3
        b = (lo + 2 * hi) / 3
        if direction * _slope(s, a) < direction * _slope(s, b)
            hi = b
        else
            lo = a
        end
    end
    return (lo + hi) / 2
end

function _branches(s)
    n = 320
    grid = [ETA_MAX * (i / n)^2 for i in 0:n]
    deriv = [_slope(s, e) for e in grid]
    all(isfinite, deriv) || error("nonfinite pressure derivative")
    turns = Float64[]
    for i in 1:n
        a = deriv[i]
        b = deriv[i + 1]
        if a == 0
            push!(turns, grid[i])
        elseif signbit(a) != signbit(b)
            push!(turns, _turning_point(s, grid[i], grid[i + 1]))
        end
    end
    for i in 2:n
        a, b, d = deriv[i - 1], deriv[i], deriv[i + 1]
        direction = 0.0
        if a > b && d > b && b > 0
            direction = 1.0
        elseif a < b && d < b && b < 0
            direction = -1.0
        end
        if direction != 0
            e = _slope_extremum(s, grid[i - 1], grid[i + 1], direction)
            if direction * _slope(s, e) < 0
                push!(turns, _turning_point(s, grid[i - 1], e))
                push!(turns, _turning_point(s, e, grid[i + 1]))
            end
        end
    end
    sort!(turns)
    bounds = Float64[0.0]
    for e in turns
        if e > bounds[end] + 2.0e-14 && e < ETA_MAX - 2.0e-14
            push!(bounds, e)
        end
    end
    push!(bounds, ETA_MAX)
    branches = Tuple{Float64,Float64}[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        if _slope(s, (lo + hi) / 2) > 0
            push!(branches, (lo, hi))
        end
    end
    return branches
end

# Invert one increasing branch with a safeguarded Newton iteration.
# Return NaN if this branch cannot attain the requested pressure.
function _invert(s, lo, hi, target)
    fl = _redp(s, lo) - target
    fh = _redp(s, hi) - target
    (fl > 0 || fh < 0) && return NaN
    fl == 0 && return lo
    fh == 0 && return hi
    if lo == 0.0 && target > 0 && 2 * target < hi
        upper = 2 * target
        fu = _redp(s, upper) - target
        if fu >= 0.0
            hi, fh = upper, fu
        end
    end
    e = (lo + hi) / 2
    for iter in 1:100
        f = _redp(s, e) - target
        f == 0.0 && return e
        if f < 0
            lo, fl = e, f
        else
            hi, fh = e, f
        end
        if hi - lo <= 4 * eps(Float64) * max(hi, 1.0e-300)
            break
        end
        slope = _slope(s, e)
        candidate = slope > 0 ? e - f / slope : NaN
        # Periodic bisection also guarantees contraction near a spinodal.
        if !(lo < candidate < hi) || iter % 4 == 0
            candidate = (lo + hi) / 2
        end
        (candidate == lo || candidate == hi) && break
        e = candidate
    end
    return abs(fl) <= abs(fh) ? lo : hi
end

function _roots(s, target, branches)
    result = Float64[]
    for (lo, hi) in branches
        e = _invert(s, lo, hi, target)
        if isfinite(e) && e > 0
            slope = _slope(s, e)
            err = abs(_redp(s, e) - target)
            tol = 2.0e-11 * target +
                  256 * eps(Float64) * e * (1 + abs(slope))
            if slope >= -1.0e-10 && err <= tol
                push!(result, e)
            end
        end
    end
    return result
end

function _select(s, roots, target, phase)
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best = first(roots)
    bestg = Inf
    for e in roots
        Z = target / e
        g = _helm(s, e) + Z - 1 - log(Z)
        if g < bestg
            best = e
            bestg = g
        end
    end
    return best
end