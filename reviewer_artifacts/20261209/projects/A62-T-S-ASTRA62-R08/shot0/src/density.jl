# Locate mechanically stable portions of an isotherm before solving
# P(rho)=Pspecified. This keeps searches on their requested branches.

function _turning_point(s, left, right)
    _, dl = _pressure_slope(s, left)
    for iteration in 1:75
        mid = (left + right) / 2.0
        if mid == left || mid == right
            return mid
        end
        _, dm = _pressure_slope(s, mid)
        isfinite(dm) || error("Nonfinite pressure derivative")
        if dm == 0.0
            return mid
        elseif (dm > 0.0) == (dl > 0.0)
            left = mid
            dl = dm
        else
            right = mid
        end
    end
    return (left + right) / 2.0
end

# A narrow negative-slope interval near a critical point can lie between
# two mesh points. Refine a shallow positive local minimum of the slope.
function _slope_minimum(s, left, right)
    for iteration in 1:42
        u = left + (right - left) / 3.0
        v = right - (right - left) / 3.0
        _, du = _pressure_slope(s, u)
        _, dv = _pressure_slope(s, v)
        if du < dv
            right = v
        else
            left = u
        end
    end
    mid = (left + right) / 2.0
    _, d = _pressure_slope(s, mid)
    return mid, d
end

function _branches(s)
    ngrid = 384
    turns = Float64[]
    left = 0.0
    _, dl = _pressure_slope(s, left)
    previous = left
    dprevious = dl

    for i in 1:ngrid
        right = ETA_MAX * (i / ngrid)^2
        _, dr = _pressure_slope(s, right)
        isfinite(dr) || error("Nonfinite PC-SAFT isotherm")
        if (dl > 0.0) != (dr > 0.0)
            push!(turns, _turning_point(s, left, right))
        elseif i > 1 && 0.0 < dl < 0.05 && dl < dprevious &&
               dl < dr && dprevious > 0.0 && dr > 0.0
            emin, dmin = _slope_minimum(s, previous, right)
            if dmin < 0.0
                push!(turns, _turning_point(s, previous, emin))
                push!(turns, _turning_point(s, emin, right))
            end
        end
        previous = left
        dprevious = dl
        left = right
        dl = dr
    end

    sort!(turns)
    bounds = Float64[0.0]
    for e in turns
        if e - bounds[end] > 1.0e-13 && e < ETA_MAX
            push!(bounds, e)
        end
    end
    push!(bounds, ETA_MAX)

    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        _, derivative = _pressure_slope(s, (lo + hi) / 2.0)
        if derivative > 0.0
            push!(intervals, (lo, hi))
        end
    end
    isempty(intervals) && error("No mechanically stable density interval")
    return intervals
end

# Safeguarded Newton iteration on a monotonically increasing interval.
# The scaled pressure is P*volume/(RT).
function _root_on_branch(s, target, interval)
    lo, hi = interval
    flo = _scaled_pressure(s, lo) - target
    fhi = _scaled_pressure(s, hi) - target
    if !(isfinite(flo) && isfinite(fhi))
        error("Nonfinite pressure bracket")
    end
    if flo > 0.0 || fhi < 0.0
        return nothing
    end
    flo == 0.0 && return lo
    fhi == 0.0 && return hi

    eta = lo == 0.0 && 0.0 < target < hi ? target : (lo + hi) / 2.0
    best = eta
    besterr = Inf
    for iteration in 1:110
        p, slope = _pressure_slope(s, eta)
        residual = p - target
        isfinite(residual) || error("Nonfinite pressure during density solve")
        if abs(residual) < besterr
            best = eta
            besterr = abs(residual)
        end
        if residual == 0.0 || abs(residual) <= 2.0e-14 * abs(target)
            return eta
        end
        if residual < 0.0
            lo = eta
        else
            hi = eta
        end
        if hi - lo <= 4.0 * eps(hi)
            break
        end
        candidate = slope > 0.0 ? eta - residual / slope : NaN
        if !isfinite(candidate) || candidate <= lo || candidate >= hi ||
           candidate == eta
            candidate = (lo + hi) / 2.0
        end
        eta = candidate
    end
    for endpoint in (lo, hi)
        err = abs(_scaled_pressure(s, endpoint) - target)
        if err < besterr
            best = endpoint
            besterr = err
        end
    end
    # Dense liquids at low pressure have cancellation in Z.
    _, slope = _pressure_slope(s, best)
    floorerr = 128.0 * eps(Float64) *
               max(abs(best * slope), best, abs(target))
    besterr <= max(1.0e-11 * abs(target), floorerr) ||
        error("Density iteration failed to close the pressure residual")
    return best
end

function _density_roots(s, target)
    roots = Float64[]
    for interval in _branches(s)
        eta = _root_on_branch(s, target, interval)
        if eta !== nothing && eta > 0.0
            _, slope = _pressure_slope(s, eta)
            if slope >= -1.0e-10
                push!(roots, eta)
            end
        end
    end
    isempty(roots) &&
        error("No stable positive density root below the close-packing limit")
    return roots
end

function _select_density(s, target, phase)
    roots = _density_roots(s, target)
    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    # At fixed T,P,x the ideal-gas Gibbs energy is the same for all
    # roots. Minimize the residual Gibbs energy from A.50.
    best = first(roots)
    gmin = Inf
    for eta in roots
        a, _ = _eos(s, eta)
        z = target / eta
        g = a + (z - 1.0) - log(z)
        if g < gmin
            gmin = g
            best = eta
        end
    end
    isfinite(gmin) || error("Unable to compare Gibbs energies")
    return best
end