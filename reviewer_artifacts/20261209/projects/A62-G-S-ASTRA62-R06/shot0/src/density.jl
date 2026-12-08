# Monotonic pressure intervals are separated by spinodals. Locating these
# before solving P(rho) avoids dependence on a single Newton starting value.

function _spinodal(k, lo, hi)
    positive = _slope(k, lo) > 0.0
    for _ in 1:70
        mid = 0.5 * (lo + hi)
        if mid == lo || mid == hi
            break
        end
        if (_slope(k, mid) > 0.0) == positive
            lo = mid
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

# Refine a sampled local extremum of the pressure slope. This also resolves
# a narrow pair of spinodals when both fall between adjacent grid points.
function _slope_extremum(k, lo, hi, direction)
    for _ in 1:42
        a = (2.0 * lo + hi) / 3.0
        b = (lo + 2.0 * hi) / 3.0
        if direction * _slope(k, a) < direction * _slope(k, b)
            hi = b
        else
            lo = a
        end
    end
    return 0.5 * (lo + hi)
end

function _bands(k)
    nodes = Float64[0.0]
    for j in -45:-9
        push!(nodes, ldexp(1.0, j))
    end
    for i in 1:192
        push!(nodes, ETA_MAX * i / 192.0)
    end

    slopes = [_slope(k, e) for e in nodes]
    all(isfinite, slopes) || error("Nonfinite PC-SAFT pressure derivative")
    edges = Float64[0.0]

    for i in 1:(length(nodes) - 1)
        if (slopes[i] > 0.0) != (slopes[i + 1] > 0.0)
            push!(edges, _spinodal(k, nodes[i], nodes[i + 1]))
        end
    end

    for i in 2:(length(nodes) - 1)
        a, b, c = slopes[i - 1], slopes[i], slopes[i + 1]
        if (a > 0.0) == (b > 0.0) && (b > 0.0) == (c > 0.0)
            direction = b > 0.0 ? 1.0 : -1.0
            if direction * b < direction * a &&
               direction * b < direction * c &&
               abs(b) < 5.0 * max(abs(a - b), abs(c - b))
                e = _slope_extremum(k, nodes[i - 1], nodes[i + 1], direction)
                if direction * _slope(k, e) < 0.0
                    push!(edges, _spinodal(k, nodes[i - 1], e))
                    push!(edges, _spinodal(k, e, nodes[i + 1]))
                end
            end
        end
    end

    push!(edges, ETA_MAX)
    sort!(edges)
    bands = Tuple{Float64,Float64}[]
    for i in 1:(length(edges) - 1)
        lo, hi = edges[i], edges[i + 1]
        if hi > lo && _slope(k, 0.5 * (lo + hi)) > 0.0
            push!(bands, (lo, hi))
        end
    end
    return bands
end

# Safeguarded Newton iteration on a mechanically stable interval.
# p is dimensionless, P*b/(RT).
function _density_root(k, band, p)
    lo, hi = band
    flo = _reduced_pressure(k, lo) - p
    fhi = _reduced_pressure(k, hi) - p
    if !(isfinite(flo) && isfinite(fhi)) || flo > 0.0 || fhi < 0.0
        return NaN
    end

    if lo == 0.0 && p < hi
        e = p
    else
        e = 0.5 * (lo + hi)
    end

    best = e
    besterr = Inf
    for _ in 1:100
        Z, slope = _curve(k, e)
        residual = e * Z - p
        if !isfinite(residual)
            return NaN
        end
        if abs(residual) < besterr
            best = e
            besterr = abs(residual)
        end
        if abs(residual) <= 2.0e-13 * p
            break
        end
        if residual > 0.0
            hi = e
        else
            lo = e
        end
        mid = 0.5 * (lo + hi)
        if mid == lo || mid == hi
            break
        end
        trial = slope > 0.0 ? e - residual / slope : mid
        if !(lo < trial < hi) || !isfinite(trial)
            trial = mid
        end
        if trial == e
            trial = mid
        end
        e = trial
    end

    Z, slope = _curve(k, best)
    # The absolute term accounts for cancellation of repulsive and
    # attractive pressure contributions on low-pressure liquid branches.
    tolerance = 5.0e-11 * p +
                128.0 * eps(Float64) * best * max(1.0, abs(slope))
    if !(0.0 < best <= ETA_MAX && slope > 0.0 &&
         isfinite(Z) && besterr <= tolerance)
        return NaN
    end
    return best
end

function _select_density(k, T, P, phase)
    p = P * k.b / (R * T)
    (isfinite(p) && p > 0.0) ||
        error("Pressure is outside the numerical range of the model")

    roots = Float64[]
    for band in _bands(k)
        e = _density_root(k, band, p)
        if isfinite(e)
            push!(roots, e)
        end
    end
    isempty(roots) &&
        error("No mechanically stable density root within the packing limit")

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    # At fixed T,P,x, the ideal-gas Gibbs energy is common to all roots.
    best = first(roots)
    bestg = Inf
    for e in roots
        Z = p / e
        g = _helm(k, e) + Z - 1.0 - log(Z)
        if g < bestg
            bestg = g
            best = e
        end
    end
    isfinite(bestg) || error("Unable to compare density-root Gibbs energies")
    return best
end