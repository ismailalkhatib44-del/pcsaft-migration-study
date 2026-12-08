# Reduced pressure q = eta*Z. Its scale in Pa depends only on T and x.
_qscale(k) = R * k.T / (k.c[4] * NUMBER_PER_MOLAR_DENSITY)
_q(k, eta) = eta * _zfactor(k, eta / k.c[4])

# Complex-step differentiation of an analytic pressure expression.
function _dq(k, eta)
    step = 1.0e-20
    return imag(_q(k, complex(eta, step))) / step
end

function _bisect_sign(f, left, right)
    fl = f(left)
    fr = f(right)
    fl == 0 && return left
    fr == 0 && return right
    isfinite(fl) && isfinite(fr) && signbit(fl) != signbit(fr) ||
        throw(CalculationError("Invalid numerical root bracket."))
    for iteration in 1:90
        middle = (left + right) / 2
        fm = f(middle)
        isfinite(fm) ||
            throw(CalculationError("Nonfinite value while refining a root."))
        if fm == 0 || right - left <= 2.0e-13 * max(abs(middle), 1.0e-4)
            return middle
        end
        if signbit(fm) == signbit(fl)
            left, fl = middle, fm
        else
            right = middle
        end
    end
    return (left + right) / 2
end

function _golden_minimum(f, left, right)
    ratio = (sqrt(5.0) - 1) / 2
    a = right - ratio * (right - left)
    b = left + ratio * (right - left)
    fa, fb = f(a), f(b)
    for iteration in 1:65
        if fa < fb
            right = b
            b, fb = a, fa
            a = right - ratio * (right - left)
            fa = f(a)
        else
            left = a
            a, fa = b, fb
            b = left + ratio * (right - left)
            fb = f(b)
        end
    end
    return fa < fb ? a : b
end

# Locate spinodals before solving pressure. Refining sampled extrema of dq
# catches narrow near-critical unstable intervals that a pressure sign scan
# can otherwise skip. There is no fixed initial liquid/vapor density guess.
function _branches(k)
    points = vcat(
        [0.0],
        exp.(collect(range(log(1.0e-12), log(0.01); length = 48))),
        collect(range(0.001, ETA_LIMIT; length = 385)),
    )
    sort!(points)
    unique!(points)
    slopes = [_dq(k, eta) for eta in points]
    all(isfinite, slopes) ||
        throw(CalculationError("The pressure curve contains a singular derivative."))

    extra = Float64[]
    for i in 2:(length(points) - 1)
        previous, current, following = slopes[i - 1], slopes[i], slopes[i + 1]
        if previous > 0 && current > 0 && following > 0 &&
           current <= previous && current <= following
            position = _golden_minimum(e -> _dq(k, e), points[i - 1], points[i + 1])
            _dq(k, position) < 0 && push!(extra, position)
        elseif previous < 0 && current < 0 && following < 0 &&
               current >= previous && current >= following
            position = _golden_minimum(e -> -_dq(k, e), points[i - 1], points[i + 1])
            _dq(k, position) > 0 && push!(extra, position)
        end
    end
    if !isempty(extra)
        append!(points, extra)
        sort!(points)
        unique!(points)
        slopes = [_dq(k, eta) for eta in points]
    end

    spinodals = Float64[]
    for i in 1:(length(points) - 1)
        fl, fr = slopes[i], slopes[i + 1]
        if fl == 0
            push!(spinodals, points[i])
        elseif signbit(fl) != signbit(fr)
            push!(spinodals, _bisect_sign(e -> _dq(k, e), points[i], points[i + 1]))
        end
    end
    sort!(spinodals)
    unique!(spinodals)
    boundaries = vcat([0.0], spinodals, [ETA_LIMIT])
    branches = NTuple{4, Float64}[]
    for i in 1:(length(boundaries) - 1)
        left, right = boundaries[i], boundaries[i + 1]
        right > left || continue
        if _dq(k, (left + right) / 2) > 0
            qleft, qright = _q(k, left), _q(k, right)
            if isfinite(qleft) && isfinite(qright) && qright > qleft
                push!(branches, (left, right, qleft, qright))
            end
        end
    end
    isempty(branches) &&
        throw(CalculationError("No mechanically stable density interval was found."))
    return branches
end

# Safeguarded Newton solve on a mechanically stable monotonic interval.
function _root_on_branch(k, target, branch)
    left, right, qleft, qright = branch
    qleft <= target <= qright || return NaN
    eta = left < target < right ? target : (left + right) / 2
    best_eta = eta
    best_error = Inf
    tolerance = 2.0e-12 * max(abs(target), 1.0e-5)
    for iteration in 1:100
        residual = _q(k, eta) - target
        isfinite(residual) || return NaN
        if abs(residual) < best_error
            best_eta, best_error = eta, abs(residual)
        end
        abs(residual) <= tolerance && return eta
        if residual < 0
            left = eta
        else
            right = eta
        end
        slope = _dq(k, eta)
        proposal = eta - residual / slope
        if !isfinite(proposal) || !(left < proposal < right)
            proposal = (left + right) / 2
        end
        proposal == eta && break
        eta = proposal
    end
    # Liquid pressure is a cancellation of large repulsive/attractive terms.
    # A small absolute allowance is needed near zero pressure.
    return best_error <= max(2.0e-8 * abs(target), 5.0e-14) ? best_eta : NaN
end

function _eta_roots_target(k, target, branches)
    roots = Float64[]
    for branch in branches
        if branch[3] <= target <= branch[4]
            eta = _root_on_branch(k, target, branch)
            if isfinite(eta) && eta > 0 && _dq(k, eta) > 0
                push!(roots, eta)
            end
        end
    end
    sort!(roots)
    unique!(roots)
    return roots
end

_eta_roots(k, pressure, branches) =
    _eta_roots_target(k, pressure / _qscale(k), branches)

function _gibbs_reduced(k, eta)
    r = eta / k.c[4]
    z = _zfactor(k, r)
    z > 0 && isfinite(z) || return Inf
    return _ares(k, r) + z - 1 - log(z)
end

function _select_eta(k, pressure, phase, branches)
    roots = _eta_roots(k, pressure, branches)
    isempty(roots) &&
        throw(CalculationError("No converged, mechanically stable density root at this pressure."))
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    gibbs = [_gibbs_reduced(k, eta) for eta in roots]
    return roots[argmin(gibbs)]
end

# Equal-Gibbs coexistence at a fixed composition. For a pure component this
# is saturation. For mixtures it is used only to initialize the full binary
# fugacity calculation; it is not reported as a binary bubble point.
function _coexistence(k, branches = _branches(k))
    length(branches) >= 2 || return nothing
    vapor_branch, liquid_branch = first(branches), last(branches)
    lower_bound = max(0.0, vapor_branch[3], liquid_branch[3])
    upper_bound = min(vapor_branch[4], liquid_branch[4])
    upper_bound > lower_bound && upper_bound > 0 || return nothing
    width = upper_bound - lower_bound
    upper = upper_bound - 1.0e-8 * width
    lower = lower_bound > 0 ? lower_bound + 1.0e-8 * width : upper * 1.0e-12
    0 < lower < upper || return nothing

    function gap(logq)
        roots = _eta_roots_target(k, exp(logq), branches)
        length(roots) >= 2 || return NaN
        return _gibbs_reduced(k, last(roots)) - _gibbs_reduced(k, first(roots))
    end

    left, right = log(lower), log(upper)
    fl, fr = gap(left), gap(right)
    if !(isfinite(fl) && isfinite(fr) && (fl == 0 || fr == 0 || signbit(fl) != signbit(fr)))
        found = false
        previous_position, previous_value = left, fl
        for position in range(left, right; length = 81)
            value = gap(position)
            if isfinite(previous_value) && isfinite(value) &&
               (value == 0 || signbit(previous_value) != signbit(value))
                left, right = previous_position, position
                fl, fr = previous_value, value
                found = true
                break
            end
            previous_position, previous_value = position, value
        end
        found || return nothing
    end

    solution = abs(fl) < abs(fr) ? left : right
    for iteration in 1:90
        middle = (left + right) / 2
        fm = gap(middle)
        isfinite(fm) || return nothing
        solution = middle
        if abs(fm) < 2.0e-10 || right - left < 2.0e-12
            break
        end
        if signbit(fm) == signbit(fl)
            left, fl = middle, fm
        else
            right, fr = middle, fm
        end
    end
    abs(gap(solution)) < 1.0e-7 || return nothing
    q = exp(solution)
    roots = _eta_roots_target(k, q, branches)
    length(roots) >= 2 || return nothing
    rl = last(roots) / (k.c[4] * NUMBER_PER_MOLAR_DENSITY)
    rv = first(roots) / (k.c[4] * NUMBER_PER_MOLAR_DENSITY)
    rl > rv * (1 + 1.0e-6) || return nothing
    return (
        P_Pa = q * _qscale(k),
        rho_liquid_mol_m3 = rl,
        rho_vapor_mol_m3 = rv,
        converged = true,
    )
end