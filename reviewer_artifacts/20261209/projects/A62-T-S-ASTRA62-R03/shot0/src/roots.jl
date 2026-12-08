# Bracketed scalar solver. Select the endpoint with the smaller residual
# when the interval can no longer be resolved by Float64.
function _bisect(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) ||
        error("nonfinite root bracket")
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ArgumentError("root is not bracketed"))
    for iteration in 1:180
        mid = lo + 0.5 * (hi - lo)
        if mid == lo || mid == hi
            return abs(flo) <= abs(fhi) ? lo : hi
        end
        fm = f(mid)
        isfinite(fm) || error("nonfinite root residual")
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return abs(flo) <= abs(fhi) ? lo : hi
end

# Refine an extremum of the pressure slope to detect a narrow pair of
# spinodals that may lie between adjacent sampling points.
function _slope_extremum(c, lo, hi, direction)
    for iteration in 1:48
        a = lo + (hi - lo) / 3.0
        b = hi - (hi - lo) / 3.0
        if direction * _slope(c, a) < direction * _slope(c, b)
            hi = b
        else
            lo = a
        end
    end
    return 0.5 * (lo + hi)
end

# The positive-slope intervals are the candidate homogeneous branches.
function _branches(c)
    ngrid = 256
    grid = [ETA_MAX * (i / ngrid)^2 for i in 0:ngrid]
    slopes = [_slope(c, e) for e in grid]
    all(isfinite, slopes) ||
        error("nonfinite isothermal pressure derivative")
    extra = Float64[]
    for i in 2:ngrid
        a, b, d = slopes[i - 1], slopes[i], slopes[i + 1]
        if b > 0.0 && b < a && b <= d
            e = _slope_extremum(c, grid[i - 1], grid[i + 1], 1.0)
            _slope(c, e) < 0.0 && push!(extra, e)
        elseif b < 0.0 && b > a && b >= d
            e = _slope_extremum(c, grid[i - 1], grid[i + 1], -1.0)
            _slope(c, e) > 0.0 && push!(extra, e)
        end
    end
    if !isempty(extra)
        append!(grid, extra)
        sort!(grid)
        slopes = [_slope(c, e) for e in grid]
    end

    cuts = Float64[0.0]
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        fa, fb = slopes[i], slopes[i + 1]
        if fa == 0.0
            a > cuts[end] && push!(cuts, a)
        elseif fb != 0.0 && signbit(fa) != signbit(fb)
            e = _bisect(t -> _slope(c, t), a, b)
            e > cuts[end] && push!(cuts, e)
        end
    end
    push!(cuts, ETA_MAX)
    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(cuts) - 1)
        lo, hi = cuts[i], cuts[i + 1]
        if hi > lo && _slope(c, 0.5 * (lo + hi)) > 0.0
            push!(intervals, (lo, hi))
        end
    end
    return intervals
end

@inline _reduced_pressure(c, eta) = eta * _z(c, eta)

function _branch_root(c, target, lo, hi)
    f(e) = _reduced_pressure(c, e) - target
    fl = f(lo)
    fh = f(hi)
    if fl > 0.0 || fh < 0.0
        return nothing
    end
    # The ideal-gas estimate keeps the dilute bracket well scaled.
    if lo == 0.0 && 0.0 < 2.0 * target < hi
        trial = 2.0 * target
        if f(trial) >= 0.0
            hi = trial
        end
    end
    return _bisect(f, lo, hi)
end

function _density_roots(c, P, T)
    target = P * c.scale / (R * T)
    isfinite(target) && target > 0.0 ||
        error("pressure is outside the representable range")
    roots = Float64[]
    for (lo, hi) in _branches(c)
        e = _branch_root(c, target, lo, hi)
        e === nothing && continue
        if e > 0.0 && _slope(c, e) > 0.0
            if isempty(roots) || abs(e - roots[end]) > 1.0e-12 * e
                push!(roots, e)
            end
        end
    end
    return roots
end