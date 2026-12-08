# The pressure in reduced coordinates is eta*Z. Its derivative is D.
# Locate mechanical turning points first so root selection is independent
# of an arbitrary starting density.

function _turning_point(c, a, b, da)
    lo, hi = a, b
    left_positive = da > 0.0
    for iteration in 1:75
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && break
        d = _mechanical(c, mid).D
        isfinite(d) || error("nonfinite isotherm derivative")
        if (d > 0.0) == left_positive
            lo = mid
        else
            hi = mid
        end
    end
    return lo + 0.5 * (hi - lo)
end

# Refine an extremum of D to detect a narrow spinodal pair near
# criticality even when both turning points lie between grid samples.
function _derivative_extremum(c, a, b, sign_d)
    lo, hi = a, b
    for iteration in 1:52
        h = (hi - lo) / 3.0
        u, v = lo + h, hi - h
        du = sign_d * _mechanical(c, u).D
        dv = sign_d * _mechanical(c, v).D
        if du <= dv
            hi = v
        else
            lo = u
        end
    end
    return 0.5 * (lo + hi)
end

function _branches(c)
    isfinite(c.volume) && c.volume > 0.0 ||
        error("invalid mixture volume scale")
    intervals = Tuple{Float64,Float64}[]
    ngrid = 480
    step = MAX_ETA / ngrid
    grid = Float64[0.0]
    for j in 36:-1:1
        push!(grid, ldexp(step, -j))
    end
    for j in 1:ngrid
        push!(grid, j == ngrid ? MAX_ETA : step * j)
    end
    slopes = [_mechanical(c, e).D for e in grid]
    all(isfinite, slopes) || error("nonfinite pressure derivative")

    extra = Float64[]
    for i in 2:(length(grid) - 1)
        l, s, r = slopes[i - 1], slopes[i], slopes[i + 1]
        if s > 0.0 && s <= l && s < r && s < 0.1
            e = _derivative_extremum(c, grid[i - 1], grid[i + 1], 1.0)
            _mechanical(c, e).D < 0.0 && push!(extra, e)
        elseif s < 0.0 && s >= l && s > r && s > -0.1
            e = _derivative_extremum(c, grid[i - 1], grid[i + 1], -1.0)
            _mechanical(c, e).D > 0.0 && push!(extra, e)
        end
    end
    if !isempty(extra)
        append!(grid, extra)
        sort!(grid)
        slopes = [_mechanical(c, e).D for e in grid]
    end

    start = 0.0
    for i in 2:length(grid)
        if (slopes[i - 1] > 0.0) != (slopes[i] > 0.0)
            turn = _turning_point(c, grid[i - 1], grid[i], slopes[i - 1])
            if slopes[i - 1] > 0.0
                turn > start && push!(intervals, (start, turn))
            else
                start = turn
            end
        end
    end
    if slopes[end] > 0.0 && MAX_ETA > start
        push!(intervals, (start, MAX_ETA))
    end
    isempty(intervals) && error("no mechanically stable density intervals")
    return intervals
end

_reduced_pressure(c, e) = e * _mechanical(c, e).Z

# Safeguarded Newton iteration on one monotone interval.
# NaN denotes a pressure outside the interval or an unsuccessful solve.
function _density_root(c, interval, target)
    lo, hi = interval
    flo = _reduced_pressure(c, lo) - target
    fhi = _reduced_pressure(c, hi) - target
    isfinite(flo) && isfinite(fhi) && flo <= 0.0 && fhi >= 0.0 ||
        return NaN
    flo == 0.0 && return lo
    fhi == 0.0 && return hi

    e = lo == 0.0 && 0.0 < target < hi ? target : 0.5 * (lo + hi)
    best = e
    besterr = Inf

    for iteration in 1:100
        me = _mechanical(c, e)
        f = e * me.Z - target
        isfinite(f) || return NaN
        if abs(f) < besterr
            best, besterr = e, abs(f)
        end
        if f == 0.0 || abs(f) <= 2.0e-13 * abs(target)
            return e
        end
        if f < 0.0
            lo = e
        else
            hi = e
        end
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && break
        trial = me.D > 0.0 ? e - f / me.D : mid
        if !(lo < trial < hi) || trial == e
            trial = mid
        end
        e = trial
    end

    # Pressure cancellation in a dense liquid limits attainable absolute
    # precision, particularly at very low saturation pressures.
    mb = _mechanical(c, best)
    roundoff = 128.0 * eps(Float64) * best *
               max(1.0, abs(mb.D), abs(mb.a))
    return besterr <= max(1.0e-10 * abs(target), roundoff) ? best : NaN
end

function _select_density(c, T, P, phase)
    target = P * c.volume / (R * T)
    isfinite(target) && target > 0.0 ||
        error("pressure outside the representable range")
    roots = Float64[]
    for interval in _branches(c)
        e = _density_root(c, interval, target)
        if isfinite(e) && e > 0.0
            mech = _mechanical(c, e)
            if isfinite(mech.D) && mech.D >= -1.0e-10
                push!(roots, e)
            end
        end
    end
    isempty(roots) && error("no converged physical density root at the requested pressure")
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    # All roots share the same ideal-gas Gibbs energy at T,P,x.
    selected = first(roots)
    minimum_g = Inf
    for e in roots
        z = target / e
        g = _mechanical(c, e).a + z - 1.0 - log(z)
        if g < minimum_g
            minimum_g = g
            selected = e
        end
    end
    isfinite(minimum_g) || error("failed Gibbs energy comparison")
    return selected
end