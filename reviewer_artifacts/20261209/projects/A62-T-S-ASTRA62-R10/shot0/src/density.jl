# A branch is a monotonically increasing density interval.
# Its endpoints are packing fractions and pressures divided by RT.
struct DensityBranch
    lo::Float64
    hi::Float64
    pmin::Float64
    pmax::Float64
end

@inline _reduced_pressure(q, e) = e * (1.0 + _zres(q, e))
@inline _p_over_rt(q, e) = _reduced_pressure(q, e) / q.fac

# d(P/RT)/d(rho_mol) = d(eta Z)/deta.
@inline function _slope(q, e)
    return imag(_reduced_pressure(q, complex(e, COMPLEX_STEP))) / COMPLEX_STEP
end

function _turning_point(q, lo, hi)
    leftpositive = _slope(q, lo) >= 0.0
    for _ in 1:72
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && break
        if (_slope(q, mid) >= 0.0) == leftpositive
            lo = mid
        else
            hi = mid
        end
    end
    return lo + 0.5 * (hi - lo)
end

# A narrow negative-slope pocket can fall entirely between grid points
# near a critical temperature. Refine sampled extrema of the slope.
function _slope_extremum(q, lo, hi, signfactor)
    for _ in 1:45
        third = (hi - lo) / 3.0
        a = lo + third
        b = hi - third
        if signfactor * _slope(q, a) < signfactor * _slope(q, b)
            hi = b
        else
            lo = a
        end
    end
    return (lo + hi) / 2.0
end

function _branches(q)
    isfinite(q.fac) && q.fac > 0.0 ||
        error("Invalid packing fraction conversion")
    ngrid = 192
    points = Vector{Float64}(undef, ngrid + 1)
    slopes = similar(points)
    for i in 0:ngrid
        e = ETA_MAX * (i / ngrid)^2
        points[i + 1] = e
        slopes[i + 1] = _slope(q, e)
    end
    all(isfinite, slopes) || error("Nonfinite pressure derivative")

    turns = Float64[]
    for i in 1:ngrid
        if (slopes[i] >= 0.0) != (slopes[i + 1] >= 0.0)
            push!(turns, _turning_point(q, points[i], points[i + 1]))
        end
    end

    for i in 2:ngrid
        a, b, d = slopes[i - 1], slopes[i], slopes[i + 1]
        if a > 0.0 && b > 0.0 && d > 0.0 && b <= a && b < d
            signfactor = 1.0
        elseif a < 0.0 && b < 0.0 && d < 0.0 && b >= a && b > d
            signfactor = -1.0
        else
            continue
        end
        e = _slope_extremum(q, points[i - 1], points[i + 1], signfactor)
        if signfactor * _slope(q, e) < 0.0
            push!(turns, _turning_point(q, points[i - 1], e))
            push!(turns, _turning_point(q, e, points[i + 1]))
        end
    end

    sort!(turns)
    push!(turns, ETA_MAX)
    result = DensityBranch[]
    lo = 0.0
    for hi in turns
        if hi > lo && _slope(q, (lo + hi) / 2.0) > 0.0
            pmin = _p_over_rt(q, lo)
            pmax = _p_over_rt(q, hi)
            if isfinite(pmin) && isfinite(pmax) && pmax > pmin
                push!(result, DensityBranch(lo, hi, pmin, pmax))
            end
        end
        lo = hi
    end
    isempty(result) && error("No mechanically stable density interval found")
    return result
end

@inline function _contains(branch::DensityBranch, p)
    return branch.pmin <= p <= branch.pmax
end

# Monotone safeguarded inversion. Keeping pressure scaled by RT makes
# the same routine usable for state calculations and phase equilibrium.
function _density(q, branch::DensityBranch, p)
    _contains(branch, p) ||
        throw(DomainError(p, "Pressure is outside the requested density branch"))
    target = p * q.fac
    lo = branch.lo
    hi = branch.hi

    if p == branch.pmin
        return lo / q.fac
    elseif p == branch.pmax
        return hi / q.fac
    end

    # Tighten the dilute-gas bracket even at extremely small pressures.
    if iszero(lo) && target > 0.0 && 2.0 * target < hi
        trial = 2.0 * target
        if _reduced_pressure(q, trial) >= target
            hi = trial
        end
    end

    best = lo
    besterr = Inf
    for _ in 1:120
        mid = lo + 0.5 * (hi - lo)
        residual = _reduced_pressure(q, mid) - target
        isfinite(residual) || error("Nonfinite pressure during density inversion")
        if abs(residual) < besterr
            best = mid
            besterr = abs(residual)
        end
        if residual == 0.0 || mid == lo || mid == hi
            break
        elseif residual > 0.0
            hi = mid
        else
            lo = mid
        end
    end

    # Dense liquids at low pressure involve cancellation in 1+Zres.
    # Account for the corresponding absolute floating-point error.
    tolerance = max(2.0e-11 * abs(target),
                    5.0e-13 * best * max(1.0, q.mbar))
    besterr <= tolerance && best > 0.0 ||
        error("Density inversion failed its pressure residual check")
    return best / q.fac
end

function _select_density(q, p, phase)
    isfinite(p) && p > 0.0 ||
        throw(DomainError(p, "Pressure divided by RT must be finite and positive"))
    intervals = _branches(q)
    roots = Float64[]
    for branch in intervals
        if _contains(branch, p)
            rho = _density(q, branch, p)
            if isfinite(rho) && rho > 0.0
                push!(roots, rho)
            end
        end
    end
    isempty(roots) &&
        error("No physical mechanically stable root at the requested temperature and pressure")

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    best = first(roots)
    bestg = Inf
    for rho in roots
        z = p / rho
        g = _helmholtz(q, rho * q.fac) + z - 1.0 - log(z)
        if isfinite(g) && g < bestg
            bestg = g
            best = rho
        end
    end
    isfinite(bestg) || error("Gibbs energy comparison failed")
    return best
end