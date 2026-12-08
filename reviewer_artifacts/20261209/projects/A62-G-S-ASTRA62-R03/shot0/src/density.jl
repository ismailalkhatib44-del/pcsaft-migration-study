# Work in eta*Z = P*volume/(R*T), where volume is eta/rho_mol.
# Its derivative with respect to eta is (dP/drho_mol)/(R*T).
@inline slope(c, eta) = pressure_curve(c, eta)[2]

function stationary_point(c, lo, hi)
    dl = slope(c, lo)
    dh = slope(c, hi)
    dl == 0.0 && return lo
    dh == 0.0 && return hi
    for _ in 1:65
        mid = 0.5 * (lo + hi)
        (mid == lo || mid == hi) && break
        dm = slope(c, mid)
        dm == 0.0 && return mid
        if (dm < 0.0) == (dl < 0.0)
            lo = mid
            dl = dm
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

# Search local extrema of the slope to resolve narrow spinodal pairs
# that can fall between two samples close to a critical point.
function slope_extremum(c, lo, hi, signfactor)
    for _ in 1:44
        a = lo + (hi - lo) / 3.0
        b = hi - (hi - lo) / 3.0
        if signfactor * slope(c, a) < signfactor * slope(c, b)
            hi = b
        else
            lo = a
        end
    end
    return 0.5 * (lo + hi)
end

function stable_intervals(c)
    n = 320
    grid = [ETA_MAX * (i / n)^2 for i in 0:n]
    derivatives = [slope(c, e) for e in grid]
    all(isfinite, derivatives) || error("Nonfinite derivative on density curve")
    bounds = Float64[0.0, ETA_MAX]
    for i in 1:n
        left = derivatives[i]
        right = derivatives[i + 1]
        if (left < 0.0) != (right < 0.0)
            push!(bounds, stationary_point(c, grid[i], grid[i + 1]))
        end
    end

    for i in 2:n
        a, b, d = derivatives[i - 1], derivatives[i], derivatives[i + 1]
        if (0.0 < b < a && b <= d) || (0.0 > b > a && b >= d)
            signfactor = b > 0.0 ? 1.0 : -1.0
            e = slope_extremum(c, grid[i - 1], grid[i + 1], signfactor)
            if signfactor * slope(c, e) < 0.0
                push!(bounds, stationary_point(c, grid[i - 1], e))
                push!(bounds, stationary_point(c, e, grid[i + 1]))
            end
        end
    end

    sort!(bounds)
    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        if hi > lo && slope(c, 0.5 * (lo + hi)) > 0.0
            push!(intervals, (lo, hi))
        end
    end
    return intervals
end

# Safeguarded Newton iteration on an increasing pressure interval.
function root_in_interval(c, target, lo, hi)
    pl = pressure_curve(c, lo)[1]
    ph = pressure_curve(c, hi)[1]
    pl <= target <= ph || return nothing
    if target == pl
        return lo
    elseif target == ph
        return hi
    end
    e = lo == 0.0 && target < hi ? target : 0.5 * (lo + hi)
    best = e
    smallest = Inf
    for _ in 1:110
        p, dp = pressure_curve(c, e)
        r = p - target
        if abs(r) < smallest
            smallest = abs(r)
            best = e
        end
        if abs(r) <= 3.0e-14 * target
            return e
        end
        if r > 0.0
            hi = e
        else
            lo = e
        end
        next = dp > 0.0 ? e - r / dp : NaN
        if !(lo < next < hi)
            next = 0.5 * (lo + hi)
        end
        if next == e || next == lo || next == hi
            break
        end
        e = next
    end
    pbest, dbest = pressure_curve(c, best)
    # Dense low-pressure states may lose digits through cancellation in Z.
    rounding = 128.0 * eps(Float64) * best * (1.0 + abs(dbest))
    abs(pbest - target) <= 2.0e-10 * target + rounding || return nothing
    return best
end

function density_roots(c, target, intervals=stable_intervals(c))
    isfinite(target) && target > 0.0 ||
        throw(DomainError(target, "Reduced pressure must be finite and positive"))
    roots = Float64[]
    for (lo, hi) in intervals
        e = root_in_interval(c, target, lo, hi)
        if e !== nothing && e > 0.0 && slope(c, e) > 0.0
            if isempty(roots) || abs(e - roots[end]) > 8.0 * eps(e)
                push!(roots, e)
            end
        end
    end
    return roots
end