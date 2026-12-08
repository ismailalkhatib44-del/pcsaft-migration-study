# Density inversion in packing fraction. A pressure isotherm can have
# several roots. Bracket its positive-slope branches using spinodals
# before solving for a specified pressure.

struct Branch
    lo::Float64
    hi::Float64
    plo::Float64
    phi::Float64
end

@inline function _pressure_slope(curve, eta)
    return _scaled_pressure_slope(curve, eta)[2]
end

function _spinodal(curve, lo, hi, slo, shi)
    slo == 0.0 && return lo
    shi == 0.0 && return hi
    for iteration in 1:75
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && return mid
        smid = _pressure_slope(curve, mid)
        smid == 0.0 && return mid
        if signbit(smid) == signbit(slo)
            lo = mid
            slo = smid
        else
            hi = mid
            shi = smid
        end
    end
    return lo + 0.5 * (hi - lo)
end

# Refine a local extremum of the pressure slope. This also resolves
# narrow spinodal pairs near a critical point when a grid misses both.
function _slope_extremum(curve, lo, hi, direction)
    for iteration in 1:48
        d = (hi - lo) / 3.0
        a = lo + d
        b = hi - d
        if direction * _pressure_slope(curve, a) <
           direction * _pressure_slope(curve, b)
            hi = b
        else
            lo = a
        end
    end
    return 0.5 * (lo + hi)
end

function _branches(curve::Curve{Float64})
    count = 480
    grid = Vector{Float64}(undef, count + 1)
    slopes = similar(grid)

    for j in 0:count
        u = j / count
        eta = MAX_PACKING * u * u
        grid[j + 1] = eta
        slopes[j + 1] = _pressure_slope(curve, eta)
    end

    all(isfinite, slopes) || return Branch[]
    turns = Float64[0.0, MAX_PACKING]

    for j in 1:count
        a = slopes[j]
        b = slopes[j + 1]
        if a == 0.0
            push!(turns, grid[j])
        elseif b == 0.0 || signbit(a) != signbit(b)
            push!(turns, _spinodal(curve, grid[j], grid[j + 1], a, b))
        end
    end

    for j in 2:count
        left = slopes[j - 1]
        center = slopes[j]
        right = slopes[j + 1]

        ismin = 0.0 < center && center < left && center <= right
        ismax = 0.0 > center && center > left && center >= right

        if ismin || ismax
            direction = ismin ? 1.0 : -1.0
            e = _slope_extremum(curve, grid[j - 1], grid[j + 1],
                                direction)
            s = _pressure_slope(curve, e)
            if signbit(s) != signbit(center) && s != 0.0
                push!(turns, _spinodal(curve, grid[j - 1], e, left, s))
                push!(turns, _spinodal(curve, e, grid[j + 1], s, right))
            end
        end
    end

    sort!(turns)
    unique!(turns)
    result = Branch[]

    for j in 1:(length(turns) - 1)
        lo = turns[j]
        hi = turns[j + 1]
        hi > lo || continue
        _pressure_slope(curve, 0.5 * (lo + hi)) > 0.0 || continue
        plo = _scaled_pressure_slope(curve, lo)[1]
        phi = _scaled_pressure_slope(curve, hi)[1]
        if isfinite(plo) && isfinite(phi) && phi > plo
            push!(result, Branch(lo, hi, plo, phi))
        end
    end

    return result
end

# Safeguarded Newton iteration on a monotone branch. At low pressure
# the ideal-gas estimate is especially accurate for the dilute root.
function _invert_branch(curve, branch::Branch, target::Float64)
    lo = branch.lo
    hi = branch.hi
    target == branch.plo && return lo
    target == branch.phi && return hi
    branch.plo < target < branch.phi || return NaN

    eta = lo == 0.0 && 0.0 < target < hi ? target : 0.5 * (lo + hi)
    best = eta
    besterr = Inf

    for iteration in 1:110
        p, slope = _scaled_pressure_slope(curve, eta)
        err = p - target
        isfinite(err) || return NaN

        if abs(err) < besterr
            besterr = abs(err)
            best = eta
        end
        if err == 0.0 || abs(err) <= 2.0e-14 * abs(target)
            return eta
        end

        if err > 0.0
            hi = eta
        else
            lo = eta
        end

        if hi - lo <= 4.0 * eps(eta)
            break
        end

        candidate = slope > 0.0 ? eta - err / slope : NaN
        if !isfinite(candidate) || !(lo < candidate < hi) ||
           candidate == eta
            candidate = lo + 0.5 * (hi - lo)
        end
        (candidate == lo || candidate == hi) && break
        eta = candidate
    end

    for candidate in (lo, hi)
        err = abs(_scaled_pressure_slope(curve, candidate)[1] - target)
        if err < besterr
            besterr = err
            best = candidate
        end
    end
    return best
end

function _roots(curve::Curve{Float64}, target::Float64, branches)
    roots = Float64[]
    isfinite(target) && target > 0.0 || return roots

    for branch in branches
        branch.plo <= target <= branch.phi || continue
        eta = _invert_branch(curve, branch, target)
        isfinite(eta) && eta > 0.0 || continue
        p, slope = _scaled_pressure_slope(curve, eta)
        slope > 0.0 || continue

        # Allow for roundoff in the cancellation of large attractive and
        # repulsive terms in the pressure of a low-pressure liquid.
        tolerance = 5.0e-11 * target +
                    128.0 * eps(Float64) * eta * max(1.0, abs(slope))
        abs(p - target) <= tolerance || continue
        if isempty(roots) || abs(eta - roots[end]) > 1.0e-12 * eta
            push!(roots, eta)
        end
    end

    return roots
end

function _select_density(curve::Curve{Float64}, T, P, phase)
    target = (P / (R * T)) * curve.pack
    branches = _branches(curve)
    roots = _roots(curve, target, branches)
    isempty(roots) && return NaN

    if phase == "vapor"
        return first(roots) / curve.pack
    elseif phase == "liquid"
        return last(roots) / curve.pack
    end

    # At fixed T, P and composition, the ideal-gas Gibbs energy is
    # common to all roots. Compare the residual Gibbs energies, A.50.
    best_eta = NaN
    best_g = Inf
    for eta in roots
        a = _alpha(curve, eta)
        Z = target / eta
        g = a + (Z - 1.0) - log(Z)
        if isfinite(g) && g < best_g
            best_eta = eta
            best_g = g
        end
    end
    return best_eta / curve.pack
end