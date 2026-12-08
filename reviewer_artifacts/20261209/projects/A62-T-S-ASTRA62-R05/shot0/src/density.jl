# Work in packing fraction. The reduced pressure eta*Z equals P*D/(RT).
# Its derivative is also (dP/dc)/(RT), where c is molar density.

@inline function _pressure_slope(s, eta::Float64)
    a = _energy(s, _radial(eta))
    return eta * (1.0 + a.r), 1.0 + 2.0 * a.r + a.rr
end

@inline _scaled_pressure(s, eta) = first(_pressure_slope(s, eta))
@inline _slope(s, eta) = last(_pressure_slope(s, eta))

function _turning_point(s, left, right)
    fl = _slope(s, left)
    fr = _slope(s, right)
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) != signbit(fr) ||
        throw(ErrorException("Invalid spinodal bracket"))
    for iteration in 1:90
        mid = left + 0.5 * (right - left)
        (mid == left || mid == right) && return mid
        fm = _slope(s, mid)
        isfinite(fm) || throw(ErrorException("Nonfinite pressure derivative"))
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
        end
    end
    return 0.5 * (left + right)
end

# Refine a sampled local extremum of dP/dc. This also finds narrow
# spinodal pairs close to a critical point when the grid misses the
# intervening sign change.
function _slope_extremum(s, left, right, orientation)
    for iteration in 1:48
        delta = (right - left) / 3.0
        a = left + delta
        b = right - delta
        if orientation * _slope(s, a) < orientation * _slope(s, b)
            right = b
        else
            left = a
        end
    end
    return 0.5 * (left + right)
end

function _branches(s)
    isfinite(s.D) && s.D > 0.0 ||
        throw(ErrorException("Invalid molecular packing volume"))

    # Quadratic spacing resolves dilute vapor spinodals as well as the
    # dense liquid region. No previous state is used as an initial guess.
    n = 256
    grid = [MAX_ETA * (i / n)^2 for i in 0:n]
    slopes = [_slope(s, e) for e in grid]
    all(isfinite, slopes) ||
        throw(ErrorException("Nonfinite pressure derivative on the density domain"))

    turns = Float64[]
    for i in 1:n
        f = slopes[i]
        g = slopes[i + 1]
        if f == 0.0
            push!(turns, grid[i])
        elseif g != 0.0 && signbit(f) != signbit(g)
            push!(turns, _turning_point(s, grid[i], grid[i + 1]))
        end
    end

    for i in 2:n
        f1, f2, f3 = slopes[i - 1], slopes[i], slopes[i + 1]
        if (f1 > 0.0 && f2 > 0.0 && f3 > 0.0 &&
            f2 <= f1 && f2 < f3) ||
           (f1 < 0.0 && f2 < 0.0 && f3 < 0.0 &&
            f2 >= f1 && f2 > f3)
            orientation = f2 > 0.0 ? 1.0 : -1.0
            extremum = _slope_extremum(s, grid[i - 1], grid[i + 1], orientation)
            if orientation * _slope(s, extremum) < 0.0
                push!(turns, _turning_point(s, grid[i - 1], extremum))
                push!(turns, _turning_point(s, extremum, grid[i + 1]))
            end
        end
    end

    sort!(turns)
    points = Float64[0.0]
    for t in turns
        if t > points[end] + 2.0e-14 && t < MAX_ETA
            push!(points, t)
        end
    end
    push!(points, MAX_ETA)

    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(points) - 1)
        lo, hi = points[i], points[i + 1]
        if _slope(s, 0.5 * (lo + hi)) > 0.0
            if !isempty(intervals) && intervals[end][2] == lo
                intervals[end] = (intervals[end][1], hi)
            else
                push!(intervals, (lo, hi))
            end
        end
    end
    isempty(intervals) &&
        throw(ErrorException("No mechanically stable density interval was found"))
    return intervals
end

# Safeguarded Newton iteration in an increasing-pressure interval.
# At the precision limit choose the endpoint with the smaller residual.
function _root(s, left, right, target)
    fl = _scaled_pressure(s, left) - target
    fr = _scaled_pressure(s, right) - target
    fl == 0.0 && return left
    fr == 0.0 && return right
    fl < 0.0 && fr > 0.0 ||
        throw(ErrorException("Pressure is outside the selected density branch"))

    if left == 0.0 && target > 0.0 && 2.0 * target < right
        trial = 2.0 * target
        ft = _scaled_pressure(s, trial) - target
        if ft > 0.0
            right = trial
            fr = ft
        end
    end

    eta = left == 0.0 && 0.0 < target < right ?
          target : left + 0.5 * (right - left)

    for iteration in 1:160
        p, dp = _pressure_slope(s, eta)
        f = p - target
        isfinite(f) && isfinite(dp) ||
            throw(ErrorException("Nonfinite pressure in density iteration"))
        if f == 0.0 || abs(f) <= 4.0e-15 * abs(target)
            return eta
        end
        if f < 0.0
            left = eta
            fl = f
        else
            right = eta
            fr = f
        end

        mid = left + 0.5 * (right - left)
        if mid == left || mid == right
            return abs(fl) < abs(fr) ? left : right
        end

        candidate = dp > 0.0 ? eta - f / dp : mid
        if !(left < candidate < right) || candidate == eta
            candidate = mid
        end
        # Occasional bisection guarantees contraction even in very
        # flat portions of the isotherm.
        eta = iteration % 8 == 0 ? mid : candidate
    end
    throw(ErrorException("Density iteration exceeded its iteration limit"))
end

function _density(s, p_over_RT, phase)
    target = p_over_RT * s.D
    isfinite(target) && target > 0.0 ||
        throw(ErrorException("Pressure is outside the numerical density range"))

    roots = Float64[]
    gibbs = Float64[]
    for (lo, hi) in _branches(s)
        pl = _scaled_pressure(s, lo)
        ph = _scaled_pressure(s, hi)
        if pl <= target <= ph
            eta = _root(s, lo, hi, target)
            eta > 0.0 || continue
            a = _energy(s, _radial(eta))
            Z = target / eta
            slope = 1.0 + 2.0 * a.r + a.rr
            if isfinite(Z) && Z > 0.0 && slope >= -1.0e-10 &&
               abs(1.0 + a.r - Z) <= 5.0e-11 * max(1.0, Z)
                push!(roots, eta / s.D)
                push!(gibbs, a.v + (Z - 1.0) - log(Z))
            end
        end
    end

    isempty(roots) &&
        throw(ErrorException("No positive-pressure density root in the physical packing range"))

    index = phase == "vapor" ? 1 :
            phase == "liquid" ? length(roots) : argmin(gibbs)
    return roots[index]
end