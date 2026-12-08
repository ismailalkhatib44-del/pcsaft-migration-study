# Pressures in this file are divided by RT, giving units of mol/m^3.
# This scales the root problem without changing its physical branches.

struct Branch
    lo::Float64
    hi::Float64
    pmin::Float64
    pmax::Float64
end

@inline function _isopoint(c, eta)
    a = _density_energy(c, eta)
    Z = 1.0 + a.r
    D = 1.0 + 2.0 * a.r + a.rr
    return (p=eta * Z / c.vol, D=D)
end

@inline _slope(c, eta) = _isopoint(c, eta).D

function _spinodal(c, left, right)
    fl = _slope(c, left)
    fr = _slope(c, right)
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) != signbit(fr) ||
        error("Spinodal is not bracketed")
    for iteration in 1:70
        mid = 0.5 * (left + right)
        (mid == left || mid == right) && return mid
        fm = _slope(c, mid)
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

# Refine a sampled extremum of dP/drho. This also detects narrow
# subcritical loops whose two spinodals fall between grid points.
function _slope_extremum(c, left, right, direction)
    fraction = 0.6180339887498949
    a = right - fraction * (right - left)
    b = left + fraction * (right - left)
    fa = direction * _slope(c, a)
    fb = direction * _slope(c, b)
    for iteration in 1:45
        if fa < fb
            right = b
            b = a
            fb = fa
            a = right - fraction * (right - left)
            fa = direction * _slope(c, a)
        else
            left = a
            a = b
            fa = fb
            b = left + fraction * (right - left)
            fb = direction * _slope(c, b)
        end
    end
    return 0.5 * (left + right)
end

function _branches(c)
    isfinite(c.vol) && c.vol > 0.0 ||
        error("Invalid conversion between packing fraction and density")
    grid_size = 240
    grid = [ETA_MAX * (i / grid_size)^2 for i in 0:grid_size]
    slopes = [_slope(c, eta) for eta in grid]
    all(isfinite, slopes) || error("Nonfinite PC-SAFT pressure derivative")
    boundaries = Float64[0.0]

    for i in 1:grid_size
        if (slopes[i] > 0.0) != (slopes[i + 1] > 0.0)
            push!(boundaries, _spinodal(c, grid[i], grid[i + 1]))
        end
    end

    for i in 2:grid_size
        a, b, d = slopes[i - 1], slopes[i], slopes[i + 1]
        positive_minimum = a > 0.0 && b > 0.0 && d > 0.0 &&
                           b <= a && b < d
        negative_maximum = a < 0.0 && b < 0.0 && d < 0.0 &&
                           b >= a && b > d
        if positive_minimum || negative_maximum
            orientation = positive_minimum ? 1.0 : -1.0
            center = _slope_extremum(c, grid[i - 1], grid[i + 1],
                                     orientation)
            if orientation * _slope(c, center) < 0.0
                push!(boundaries, _spinodal(c, grid[i - 1], center))
                push!(boundaries, _spinodal(c, center, grid[i + 1]))
            end
        end
    end

    push!(boundaries, ETA_MAX)
    sort!(boundaries)
    unique!(boundaries)
    result = Branch[]
    for i in 1:(length(boundaries) - 1)
        lo, hi = boundaries[i], boundaries[i + 1]
        if hi > lo && _slope(c, 0.5 * (lo + hi)) > 0.0
            pmin = _isopoint(c, lo).p
            pmax = _isopoint(c, hi).p
            if pmax > pmin
                push!(result, Branch(lo, hi, pmin, pmax))
            end
        end
    end
    isempty(result) && error("No mechanically stable density interval found")
    return result
end

# Safeguarded Newton iteration within one increasing pressure interval.
# Return nothing if the target is outside this branch.
function _density(c, branch::Branch, target)
    if target < branch.pmin || target > branch.pmax
        return nothing
    end
    target == branch.pmin && return branch.lo / c.vol
    target == branch.pmax && return branch.hi / c.vol

    left = branch.lo
    right = branch.hi
    t = target * c.vol
    eta = left == 0.0 && 0.0 < t < right ? t : 0.5 * (left + right)
    besteta = eta
    besterr = Inf

    for iteration in 1:110
        a = _density_energy(c, eta)
        residual = eta * (1.0 + a.r) - t
        slope = 1.0 + 2.0 * a.r + a.rr
        if abs(residual) < besterr
            besteta = eta
            besterr = abs(residual)
        end
        if residual == 0.0 ||
           abs(residual) <= 8.0 * eps(Float64) * abs(t)
            return eta / c.vol
        end

        if residual < 0.0
            left = eta
        else
            right = eta
        end
        midpoint = 0.5 * (left + right)
        if midpoint == left || midpoint == right
            break
        end
        trial = eta - residual / slope
        if slope <= 0.0 || !isfinite(trial) ||
           trial <= left || trial >= right || trial == eta
            trial = midpoint
        end
        eta = trial
    end

    # Near a liquid root, cancellation in Z sets an absolute roundoff
    # floor on the scaled pressure residual, even at very low pressure.
    tolerance = 2.0e-11 * abs(t) + 5.0e-13 * besteta
    besterr <= tolerance ||
        error("Density iteration did not converge on a stable branch")
    return besteta / c.vol
end

function _select_density(c, target, phase)
    roots = Float64[]
    for branch in _branches(c)
        rho = _density(c, branch, target)
        if rho !== nothing && isfinite(rho) && rho > 0.0
            push!(roots, rho)
        end
    end
    isempty(roots) &&
        error("No physical density root at the requested pressure")
    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    # At fixed T,P,x the ideal Gibbs reference is common to all roots.
    best = first(roots)
    minimum_g = Inf
    for rho in roots
        Z = target / rho
        a = _alpha(c, rho * c.vol)
        g = a + (Z - 1.0) - log(Z)
        if g < minimum_g
            best = rho
            minimum_g = g
        end
    end
    isfinite(minimum_g) || error("Could not select a stable density root")
    return best
end