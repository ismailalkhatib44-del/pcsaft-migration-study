# Reduced pressure p = P*b/(R*T) = eta*Z.
@inline _p(c, e) = e * (1.0 + _zres(c, e))

# Positive slope corresponds to positive isothermal bulk modulus.
@inline function _slope(c, e)
    t = complex(e, CS_STEP)
    return imag(_p(c, t)) / CS_STEP
end

function _turning_point(c, a, b)
    fa = _slope(c, a)
    fb = _slope(c, b)
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        error("Unbracketed pressure turning point")
    for iteration in 1:80
        mid = a + 0.5 * (b - a)
        (mid == a || mid == b) && return mid
        fm = _slope(c, mid)
        isfinite(fm) || error("Nonfinite pressure derivative")
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fa)
            a = mid
            fa = fm
        else
            b = mid
        end
    end
    return a + 0.5 * (b - a)
end

# Resolve a narrow negative-slope interval near a critical point when
# the sampled local minimum lies just above zero.
function _slope_minimum(c, a, b)
    r = 0.6180339887498949
    left = b - r * (b - a)
    right = a + r * (b - a)
    fl = _slope(c, left)
    fr = _slope(c, right)
    for iteration in 1:48
        if fl < fr
            b = right
            right = left
            fr = fl
            left = b - r * (b - a)
            fl = _slope(c, left)
        else
            a = left
            left = right
            fl = fr
            right = a + r * (b - a)
            fr = _slope(c, right)
        end
    end
    return fl < fr ? (left, fl) : (right, fr)
end

# Locate mechanically stable intervals once per fixed isotherm and
# composition. Auxiliary logarithmic points cover very dilute extrema.
function _branches(c)
    isfinite(c.b) && c.b > 0.0 ||
        error("Invalid mixture packing-volume parameter")
    ngrid = 384
    de = ETA_MAX / ngrid
    grid = Float64[0.0]
    for i in 40:-1:1
        push!(grid, ldexp(de, -i))
    end
    for i in 1:ngrid
        push!(grid, i == ngrid ? ETA_MAX : de * i)
    end

    slopes = [_slope(c, e) for e in grid]
    all(isfinite, slopes) ||
        error("Nonfinite derivative while finding density branches")

    turns = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        fa, fb = slopes[i], slopes[i + 1]
        if fa == 0.0
            push!(turns, a)
        elseif fb != 0.0 && signbit(fa) != signbit(fb)
            push!(turns, _turning_point(c, a, b))
        end
    end

    for i in 2:(length(grid) - 1)
        fl, fm, fr = slopes[i - 1], slopes[i], slopes[i + 1]
        if 0.0 < fm < fl && fm < fr &&
           fm < 2.0 * max(fl - fm, fr - fm)
            a, b = grid[i - 1], grid[i + 1]
            emin, fmin = _slope_minimum(c, a, b)
            if fmin < 0.0
                push!(turns, _turning_point(c, a, emin))
                push!(turns, _turning_point(c, emin, b))
            end
        end
    end

    sort!(turns)
    bounds = Float64[0.0]
    for t in turns
        if t > bounds[end] && t < ETA_MAX
            push!(bounds, t)
        end
    end
    push!(bounds, ETA_MAX)

    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(bounds) - 1)
        a, b = bounds[i], bounds[i + 1]
        if _slope(c, 0.5 * (a + b)) > 0.0
            push!(intervals, (a, b))
        end
    end
    isempty(intervals) && error("No mechanically stable density interval")
    return intervals
end

# Safeguarded Newton iteration on an increasing branch. The pressure
# residual and the representable spacing of eta both limit refinement.
function _density_root(c, branch, target)
    lo, hi = branch
    flo = _p(c, lo) - target
    fhi = _p(c, hi) - target
    flo <= 0.0 && fhi >= 0.0 ||
        throw(DomainError(target, "Pressure is outside the density branch"))
    flo == 0.0 && return lo
    fhi == 0.0 && return hi

    e = lo == 0.0 && 0.0 < target < hi ? target : 0.5 * (lo + hi)
    best = e
    besterr = Inf

    for iteration in 1:100
        residual = _p(c, e) - target
        isfinite(residual) || error("Nonfinite pressure in density iteration")
        if abs(residual) < besterr
            besterr = abs(residual)
            best = e
        end
        if residual == 0.0 ||
           abs(residual) <= 8.0 * eps(Float64) * abs(target)
            return e
        end

        if residual < 0.0
            lo = e
        else
            hi = e
        end

        if hi - lo <= 4.0 * eps(e)
            break
        end

        slope = _slope(c, e)
        trial = slope > 0.0 ? e - residual / slope : NaN
        if !isfinite(trial) || !(lo < trial < hi) || trial == e
            trial = lo + 0.5 * (hi - lo)
        end
        if trial == lo || trial == hi
            break
        end
        e = trial
    end

    # In a low-pressure liquid, Z is obtained by cancellation of large
    # terms. Allow the pressure error of a few floating-point eta steps.
    floorerr = 256.0 * eps(Float64) * best *
               (1.0 + abs(_slope(c, best)) + abs(_zres(c, best)))
    besterr <= 5.0e-11 * abs(target) + floorerr ||
        error("Density solve did not converge")
    return best
end

function _select_root(c, target, phase)
    branches = _branches(c)
    roots = Float64[]
    for branch in branches
        lo, hi = branch
        if _p(c, lo) <= target <= _p(c, hi)
            e = _density_root(c, branch, target)
            if e > 0.0 && _slope(c, e) >= -1.0e-10
                push!(roots, e)
            end
        end
    end

    isempty(roots) &&
        throw(DomainError(target, "No physical density root at this pressure"))

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    # At fixed composition, the ideal-gas Gibbs term at T,P is common
    # to all roots. A.50 therefore determines the preferred root.
    best = first(roots)
    gbest = Inf
    for e in roots
        Z = target / e
        g = _ares(c, e) + Z - 1.0 - log(Z)
        if isfinite(g) && g < gbest
            best = e
            gbest = g
        end
    end
    isfinite(gbest) || error("Unable to rank density roots by Gibbs energy")
    return best
end