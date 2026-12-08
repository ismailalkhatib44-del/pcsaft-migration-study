# The dimensionless pressure coordinate is q = P*b/(R*T) = eta*Z.
# Its derivative with respect to eta is (dP/drho)/(R*T).

@inline _slope(c, eta) = _density_data(c, eta).slope
@inline _qvalue(c, eta) = eta*_density_data(c, eta).Z

function _turning_point(c, lo, hi)
    sl = _slope(c, lo)
    sh = _slope(c, hi)
    sl == 0.0 && return lo
    sh == 0.0 && return hi
    for _ in 1:70
        mid = lo + 0.5*(hi-lo)
        (mid == lo || mid == hi) && break
        sm = _slope(c, mid)
        sm == 0.0 && return mid
        if signbit(sm) == signbit(sl)
            lo = mid
            sl = sm
        else
            hi = mid
            sh = sm
        end
    end
    return abs(sl) < abs(sh) ? lo : hi
end

# Resolve a shallow spinodal pair that could fall between grid samples
# close to a critical point.
function _slope_extremum(c, lo, hi, direction)
    for _ in 1:55
        a = lo + (hi-lo)/3.0
        b = hi - (hi-lo)/3.0
        if direction*_slope(c, a) < direction*_slope(c, b)
            hi = b
        else
            lo = a
        end
    end
    return 0.5*(lo+hi)
end

function _increasing_intervals(c)
    n = 384
    grid = Vector{Float64}(undef, n+1)
    slopes = similar(grid)
    for i in 0:n
        eta = ETA_MAX*_cube(i/n)
        grid[i+1] = eta
        slopes[i+1] = _slope(c, eta)
    end
    all(isfinite, slopes) ||
        error("nonfinite PC-SAFT pressure derivative in density search")
    turns = Float64[0.0]
    for i in 1:n
        a, b = slopes[i], slopes[i+1]
        if signbit(a) != signbit(b)
            push!(turns, _turning_point(c, grid[i], grid[i+1]))
        end
    end
    for i in 2:n
        a, b, d = slopes[i-1], slopes[i], slopes[i+1]
        if signbit(a) == signbit(b) && signbit(b) == signbit(d) &&
           abs(b) < abs(a) && abs(b) < abs(d)
            direction = signbit(b) ? -1.0 : 1.0
            e = _slope_extremum(c, grid[i-1], grid[i+1], direction)
            if direction*_slope(c, e) < 0.0
                push!(turns, _turning_point(c, grid[i-1], e))
                push!(turns, _turning_point(c, e, grid[i+1]))
            end
        end
    end
    push!(turns, ETA_MAX)
    sort!(turns)
    unique!(turns)
    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(turns)-1)
        a, b = turns[i], turns[i+1]
        if b > a && _slope(c, 0.5*(a+b)) > 0.0
            push!(intervals, (a, b))
        end
    end
    return intervals
end

# Safeguarded Newton iteration on one increasing pressure branch.
# The best representable eta is retained when pressure cancellation
# prevents further relative improvement in a dense liquid.
function _branch_root(c, target, lower, upper)
    lo, hi = lower, upper
    flo = _qvalue(c, lo)-target
    fhi = _qvalue(c, hi)-target
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    (flo < 0.0 && fhi > 0.0) || return nothing

    e = lo == 0.0 && 0.0 < target < hi ? target : 0.5*(lo+hi)
    best = abs(flo) < abs(fhi) ? lo : hi
    besterror = min(abs(flo), abs(fhi))
    for _ in 1:110
        d = _density_data(c, e)
        residual = e*d.Z-target
        isfinite(residual) || return nothing
        if abs(residual) < besterror
            best = e
            besterror = abs(residual)
        end
        if residual == 0.0 || abs(residual) <= 4.0e-15*abs(target)
            return e
        end
        if residual > 0.0
            hi = e
        else
            lo = e
        end
        midpoint = lo + 0.5*(hi-lo)
        (midpoint == lo || midpoint == hi) && break
        candidate = d.slope > 0.0 ? e-residual/d.slope : midpoint
        if !(lo < candidate < hi) || candidate == e
            candidate = midpoint
        end
        e = candidate
    end
    slope = abs(_slope(c, best))
    tol = 2.0e-12*abs(target) +
          128.0*eps(Float64)*best*max(1.0, slope)
    return besterror <= tol ? best : nothing
end

function _density_roots(c, q, intervals)
    isfinite(q) && q > 0.0 ||
        throw(DomainError(q, "invalid reduced pressure"))
    roots = Float64[]
    for (lo, hi) in intervals
        qlo, qhi = _qvalue(c, lo), _qvalue(c, hi)
        if qlo <= q <= qhi
            eta = _branch_root(c, q, lo, hi)
            if eta !== nothing && eta > 0.0 && _slope(c, eta) > 0.0
                if isempty(roots) || abs(eta-roots[end]) > 32.0*eps(eta)
                    push!(roots, eta)
                end
            end
        end
    end
    return roots
end

function _select_root(c, q, phase)
    intervals = _increasing_intervals(c)
    roots = _density_roots(c, q, intervals)
    isempty(roots) &&
        error("no converged mechanically stable density below close packing")
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    best = first(roots)
    minimum_g = Inf
    for eta in roots
        Z = q/eta
        g = _helmholtz(c, eta) + (Z-1.0) - log(Z)
        if g < minimum_g
            minimum_g = g
            best = eta
        end
    end
    isfinite(minimum_g) || error("Gibbs energy comparison failed")
    return best
end