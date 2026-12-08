# Isolate mechanically stable portions of the isotherm in packing
# fraction. Refining sampled extrema of the slope helps resolve two
# nearby spinodals close to a critical point.

function _slope_extremum(g, left, right, direction)
    a = left
    b = right
    for iteration in 1:42
        u = a + (b-a)/3.0
        v = b - (b-a)/3.0
        if direction*_slope(g, u) < direction*_slope(g, v)
            b = v
        else
            a = u
        end
    end
    return 0.5*(a+b)
end

function _spinodal(g, left, right)
    a, b = left, right
    fa = _slope(g, a)
    fb = _slope(g, b)
    fa == 0.0 && return a
    fb == 0.0 && return b
    for iteration in 1:75
        mid = a + 0.5*(b-a)
        (mid == a || mid == b) && break
        fm = _slope(g, mid)
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fa)
            a = mid
            fa = fm
        else
            b = mid
        end
    end
    return a + 0.5*(b-a)
end

function _branches(g)
    count = 192
    grid = [ETA_MAX*(i/count)^2 for i in 0:count]
    slopes = [_slope(g, e) for e in grid]
    all(isfinite, slopes) || error("nonfinite isothermal pressure derivative")

    extra = Float64[]
    for i in 2:count
        fl, fm, fr = slopes[i-1], slopes[i], slopes[i+1]
        if 0.0 < fm < fl && fm <= fr
            e = _slope_extremum(g, grid[i-1], grid[i+1], 1.0)
            _slope(g, e) < 0.0 && push!(extra, e)
        elseif 0.0 > fm > fl && fm >= fr
            e = _slope_extremum(g, grid[i-1], grid[i+1], -1.0)
            _slope(g, e) > 0.0 && push!(extra, e)
        end
    end

    if !isempty(extra)
        append!(grid, extra)
        sort!(grid)
        slopes = [_slope(g, e) for e in grid]
    end

    turns = Float64[0.0]
    for i in 1:(length(grid)-1)
        l, r = slopes[i], slopes[i+1]
        if l == 0.0
            if grid[i] > turns[end] + 1.0e-14
                push!(turns, grid[i])
            end
        elseif r != 0.0 && signbit(l) != signbit(r)
            e = _spinodal(g, grid[i], grid[i+1])
            if e > turns[end] + 1.0e-14
                push!(turns, e)
            end
        end
    end
    push!(turns, ETA_MAX)
    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(turns)-1)
        a, b = turns[i], turns[i+1]
        if b > a && _slope(g, 0.5*(a+b)) > 0.0
            push!(intervals, (a, b))
        end
    end
    return intervals
end

# Solve eta*Z = w on an increasing branch. The upper bound may be
# contracted analytically in the dilute limit before bisection.
function _branch_root(g, w, interval)
    a, b = interval
    fa = _reduced_pressure(g, a) - w
    fb = _reduced_pressure(g, b) - w
    (isfinite(fa) && isfinite(fb)) || return NaN
    fa == 0.0 && return a
    fb == 0.0 && return b
    (fa < 0.0 && fb > 0.0) || return NaN

    if a == 0.0 && 0.0 < 2.0*w < b
        trial = 2.0*w
        ft = _reduced_pressure(g, trial) - w
        if ft >= 0.0
            b, fb = trial, ft
        else
            a, fa = trial, ft
        end
    end

    for iteration in 1:110
        mid = a + 0.5*(b-a)
        (mid == a || mid == b) && break
        fm = _reduced_pressure(g, mid) - w
        isfinite(fm) || return NaN
        if fm == 0.0 || abs(fm) <= 4.0*eps(Float64)*abs(w)
            return mid
        elseif fm < 0.0
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    return abs(fa) <= abs(fb) ? a : b
end

function _density_roots(g, target)
    w = g.b*target
    roots = Float64[]
    for interval in _branches(g)
        e = _branch_root(g, w, interval)
        if isfinite(e) && e > 0.0 && _slope(g, e) >= -1.0e-10
            res = abs(_reduced_pressure(g, e) - w)
            tol = 2.0e-10*abs(w) + 2.0e-13*max(1.0, g.mbar)
            if res <= tol && (isempty(roots) || e > roots[end] + 1.0e-13)
                push!(roots, e)
            end
        end
    end
    return roots
end