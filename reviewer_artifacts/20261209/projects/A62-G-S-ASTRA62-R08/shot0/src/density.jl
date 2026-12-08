# Work with dimensionless pressure eta*Z. A mechanically stable
# interval has positive derivative D = d(eta*Z)/deta.

@inline function _reduced_pressure(c, eta)
    eta*_mechanical(c, eta).Z
end

@inline _D(c, eta) = _mechanical(c, eta).D

function _turning_point(c, left, right)
    fl = _D(c, left)
    fr = _D(c, right)
    fl == 0.0 && return left
    fr == 0.0 && return right
    for iteration in 1:65
        mid = 0.5*(left+right)
        (mid == left || mid == right) && break
        fm = _D(c, mid)
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
        end
    end
    0.5*(left+right)
end

# Refine an extremum of D to detect a narrow pair of spinodals
# near a critical point even if both lie within one mesh cell.
function _slope_extremum(c, left, right, direction)
    g = 0.6180339887498949
    a = right - g*(right-left)
    b = left + g*(right-left)
    fa = direction*_D(c, a)
    fb = direction*_D(c, b)
    for iteration in 1:42
        if fa <= fb
            right = b
            b = a
            fb = fa
            a = right - g*(right-left)
            fa = direction*_D(c, a)
        else
            left = a
            a = b
            fa = fb
            b = left + g*(right-left)
            fb = direction*_D(c, b)
        end
    end
    0.5*(left+right)
end

function _branches(c)
    n = 384
    grid = [ETA_MAX*(i/n)^2 for i in 0:n]
    slopes = [_D(c, e) for e in grid]
    all(isfinite, slopes) ||
        throw(DomainError(c.b, "nonfinite pressure derivative"))

    extra = Float64[]
    for i in 2:n
        l, v, r = slopes[i-1], slopes[i], slopes[i+1]
        if v > 0.0 && v <= l && v < r
            e = _slope_extremum(c, grid[i-1], grid[i+1], 1.0)
            _D(c, e) < 0.0 && push!(extra, e)
        elseif v < 0.0 && v >= l && v > r
            e = _slope_extremum(c, grid[i-1], grid[i+1], -1.0)
            _D(c, e) > 0.0 && push!(extra, e)
        end
    end

    if !isempty(extra)
        append!(grid, extra)
        sort!(grid)
        slopes = [_D(c, e) for e in grid]
    end

    cuts = Float64[0.0]
    for i in 1:(length(grid)-1)
        a, b = slopes[i], slopes[i+1]
        if (a < 0.0) != (b < 0.0)
            e = _turning_point(c, grid[i], grid[i+1])
            if e > cuts[end] + 8.0*eps(Float64)
                push!(cuts, e)
            end
        end
    end
    if cuts[end] < ETA_MAX
        push!(cuts, ETA_MAX)
    end

    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(cuts)-1)
        lo, hi = cuts[i], cuts[i+1]
        if _D(c, 0.5*(lo+hi)) > 0.0
            push!(intervals, (lo, hi))
        end
    end
    intervals
end

# Safeguarded Newton inversion on a single increasing interval.
# A failed bracket or a failed residual check produces nothing.
function _invert(c, interval, target)
    lo, hi = interval
    flo = _reduced_pressure(c, lo) - target
    fhi = _reduced_pressure(c, hi) - target
    if !(isfinite(flo) && isfinite(fhi) && flo <= 0.0 && fhi >= 0.0)
        return nothing
    end
    flo == 0.0 && return lo
    fhi == 0.0 && return hi

    e = lo == 0.0 ? min(target, 0.5*hi) : 0.5*(lo+hi)
    if !(lo < e < hi)
        e = 0.5*(lo+hi)
    end
    best = e
    besterr = Inf

    for iteration in 1:110
        s = _mechanical(c, e)
        residual = e*s.Z - target
        isfinite(residual) || return nothing
        err = abs(residual)
        if err < besterr
            besterr = err
            best = e
        end
        if err <= 2.0e-14*abs(target) || residual == 0.0
            return e
        end
        if residual < 0.0
            lo = e
        else
            hi = e
        end
        next = e - residual/s.D
        if !(lo < next < hi) || !isfinite(next)
            next = 0.5*(lo+hi)
        end
        if next == e || next == lo || next == hi
            break
        end
        e = next
    end

    # Near zero pressure a dense root can be limited by cancellation
    # in Z. Account for the attainable spacing of the pressure values.
    s = _mechanical(c, best)
    rounding = 128.0*eps(Float64)*best*max(1.0, abs(s.D), abs(s.Z))
    besterr <= max(2.0e-11*abs(target), rounding) ? best : nothing
end

function _roots(c, target)
    roots = Float64[]
    for interval in _branches(c)
        e = _invert(c, interval, target)
        if e !== nothing && e > 0.0
            s = _mechanical(c, e)
            if s.D > 0.0 && isfinite(s.a)
                if isempty(roots) || abs(e-roots[end]) > 2.0e-13
                    push!(roots, e)
                end
            end
        end
    end
    roots
end

function _density(c, T, P, phase)
    target = c.b*(P/(R*T))
    (isfinite(target) && target > 0.0) ||
        throw(DomainError(P, "reduced pressure exceeds the numerical range"))
    roots = _roots(c, target)
    isempty(roots) &&
        throw(ErrorException("no mechanically stable density root in the physical packing range"))

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    # At fixed T, P and x the ideal-gas Gibbs contribution is common
    # to every root. Compare the residual Gibbs energies (A.50).
    best = first(roots)
    lowest = Inf
    for e in roots
        s = _mechanical(c, e)
        Z = target/e
        g = s.a + (Z-1.0) - log(Z)
        if g < lowest
            lowest = g
            best = e
        end
    end
    isfinite(lowest) || throw(ErrorException("Gibbs root selection failed"))
    best
end