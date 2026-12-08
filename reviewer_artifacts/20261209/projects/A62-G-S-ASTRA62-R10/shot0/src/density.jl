# Work in reduced pressure eta*Z = b*P/(RT).
@inline function _reduced_pressure(p, eta)
    state = _mechanical(p, eta)
    eta * state.Z
end

@inline _slope(p, eta) = _mechanical(p, eta).slope

function _bisect_slope(p, left, right)
    fl = _slope(p, left)
    fr = _slope(p, right)
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) != signbit(fr) ||
        throw(ArgumentError("spinodal interval does not bracket a root"))
    for iteration in 1:80
        mid = 0.5 * (left + right)
        (mid == left || mid == right) && return mid
        fm = _slope(p, mid)
        isfinite(fm) || error("nonfinite pressure derivative")
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
        end
    end
    0.5 * (left + right)
end

# Refine a sampled local extremum to detect narrow near-critical loops
# whose two spinodals could otherwise fall between grid points.
function _slope_extremum(p, lo, hi, direction)
    ratio = 0.6180339887498949
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa = direction * _slope(p, a)
    fb = direction * _slope(p, b)
    for iteration in 1:48
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - ratio * (hi - lo)
            fa = direction * _slope(p, a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + ratio * (hi - lo)
            fb = direction * _slope(p, b)
        end
    end
    0.5 * (lo + hi)
end

function _spinodals(p)
    count = 384
    points = Vector{Float64}(undef, count + 1)
    slopes = similar(points)
    roots = Float64[]
    for i in 0:count
        e = MAX_ETA * (i / count)^2
        points[i + 1] = e
        s = _slope(p, e)
        isfinite(s) || error("nonfinite pressure derivative during density search")
        slopes[i + 1] = s
    end

    for i in 1:count
        a, b = points[i], points[i + 1]
        fa, fb = slopes[i], slopes[i + 1]
        if fa == 0.0
            push!(roots, a)
        elseif fb != 0.0 && signbit(fa) != signbit(fb)
            push!(roots, _bisect_slope(p, a, b))
        end
    end

    for i in 2:count
        l, c, r = slopes[i - 1], slopes[i], slopes[i + 1]
        direction = 0.0
        if l > 0.0 && c > 0.0 && r > 0.0 && c <= l && c < r
            direction = 1.0
        elseif l < 0.0 && c < 0.0 && r < 0.0 && c >= l && c > r
            direction = -1.0
        end
        if direction != 0.0
            lo, hi = points[i - 1], points[i + 1]
            extremum = _slope_extremum(p, lo, hi, direction)
            if direction * _slope(p, extremum) < 0.0
                push!(roots, _bisect_slope(p, lo, extremum))
                push!(roots, _bisect_slope(p, extremum, hi))
            end
        end
    end

    sort!(roots)
    unique_roots = Float64[]
    for e in roots
        if 0.0 < e < MAX_ETA &&
           (isempty(unique_roots) || e - unique_roots[end] > 2.0e-12)
            push!(unique_roots, e)
        end
    end
    unique_roots
end

# Safeguarded Newton iteration on one increasing part of the isotherm.
function _increasing_root(p, target, left, right)
    fl = _reduced_pressure(p, left) - target
    fr = _reduced_pressure(p, right) - target
    fl <= 0.0 <= fr || error("pressure root is outside the supplied bracket")
    fl == 0.0 && return left
    fr == 0.0 && return right

    e = left == 0.0 && 0.0 < target < right ?
        target : 0.5 * (left + right)
    best = e
    best_error = Inf
    for iteration in 1:100
        state = _mechanical(p, e)
        residual = e * state.Z - target
        isfinite(residual) || error("nonfinite pressure during density iteration")
        if abs(residual) < best_error
            best_error = abs(residual)
            best = e
        end
        if residual == 0.0 || abs(residual) <= 2.0e-14 * abs(target)
            return e
        end

        if residual < 0.0
            left = e
        else
            right = e
        end
        mid = 0.5 * (left + right)
        (mid == left || mid == right) && break
        trial = state.slope > 0.0 ? e - residual / state.slope : mid
        if !(left < trial < right) || trial == e
            trial = mid
        end
        e = trial
    end

    s = _mechanical(p, best)
    tolerance = max(2.0e-10 * abs(target),
                    128.0 * eps(Float64) * best *
                    max(1.0, abs(s.slope), abs(s.Z)))
    best_error <= tolerance || error("density iteration failed to converge")
    best
end

function _density_roots(p, target, turning_points = _spinodals(p))
    target > 0.0 && isfinite(target) ||
        throw(DomainError(target, "invalid reduced pressure"))
    bounds = vcat(0.0, turning_points, MAX_ETA)
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        _slope(p, 0.5 * (lo + hi)) > 0.0 || continue
        pl = _reduced_pressure(p, lo)
        ph = _reduced_pressure(p, hi)
        if pl <= target <= ph
            e = _increasing_root(p, target, lo, hi)
            if e > 0.0 && _slope(p, e) >= -1.0e-10 &&
               (isempty(roots) || abs(e - roots[end]) > 1.0e-12)
                push!(roots, e)
            end
        end
    end
    isempty(roots) &&
        error("no mechanically admissible density root in the packing domain")
    roots
end

function _select_density(p, target, phase)
    roots = _density_roots(p, target)
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    length(roots) == 1 && return roots[1]

    # At fixed composition, T and P the ideal-gas reference is common
    # to all roots. Minimize residual Gibbs energy (equation A.50).
    best = roots[1]
    gbest = Inf
    for e in roots
        z = target / e
        g = _helmholtz(p, e) + z - 1.0 - log(z)
        if g < gbest
            best = e
            gbest = g
        end
    end
    isfinite(gbest) || error("could not compare density-root Gibbs energies")
    best
end