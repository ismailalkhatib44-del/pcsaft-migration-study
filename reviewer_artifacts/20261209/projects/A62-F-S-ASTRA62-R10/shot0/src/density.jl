# Pressures internal to density inversion are P/(RT), in mol/m^3.
struct DensityBranch
    lo::Float64
    hi::Float64
    pmin::Float64
    pmax::Float64
end

@inline _reduced_pressure(c, eta) = (eta / c.b) * _Z(c, eta)

function _pressure_ok(c, eta, target)
    value = _reduced_pressure(c, eta)
    # Dense liquids at small pressure lose precision in 1 + Zres.
    tolerance = 2.0e-10 * abs(target) + 3.0e-13 * (eta / c.b)
    return isfinite(value) && abs(value - target) <= tolerance
end

function _spinodal(c, lo, hi, flo)
    for iteration in 1:70
        mid = 0.5 * (lo + hi)
        (mid == lo || mid == hi) && break
        fm = _stiffness(c, mid)
        isfinite(fm) || error("Nonfinite derivative during spinodal search")
        if (fm < 0.0) == (flo < 0.0)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

# A small negative stiffness pocket can fall between grid points
# close to criticality. Refine sampled local minima independently.
function _minimum_stiffness(c, lo, hi)
    for iteration in 1:48
        a = lo + (hi - lo) / 3.0
        b = hi - (hi - lo) / 3.0
        if _stiffness(c, a) <= _stiffness(c, b)
            hi = b
        else
            lo = a
        end
    end
    mid = 0.5 * (lo + hi)
    return mid, _stiffness(c, mid)
end

function _branches(c)
    isfinite(c.b) && c.b > 0.0 ||
        error("Invalid packing-fraction scale")
    N = 192
    grid = Vector{Float64}(undef, N + 1)
    slopes = similar(grid)
    for i in 0:N
        e = ETA_MAX * (i / N)^2
        grid[i + 1] = e
        slopes[i + 1] = _stiffness(c, e)
    end
    all(isfinite, slopes) ||
        error("Nonfinite isothermal pressure derivative")

    turns = Float64[]
    for i in 1:N
        if (slopes[i] < 0.0) != (slopes[i + 1] < 0.0)
            push!(turns, _spinodal(c, grid[i], grid[i + 1], slopes[i]))
        end
    end

    for i in 2:N
        if 0.0 <= slopes[i] < 0.05 &&
           slopes[i] <= slopes[i - 1] && slopes[i] < slopes[i + 1] &&
           slopes[i - 1] >= 0.0 && slopes[i + 1] >= 0.0
            em, sm = _minimum_stiffness(c, grid[i - 1], grid[i + 1])
            if sm < -1.0e-13
                push!(turns, _spinodal(c, grid[i - 1], em, slopes[i - 1]))
                push!(turns, _spinodal(c, em, grid[i + 1], sm))
            end
        end
    end

    sort!(turns)
    bounds = Float64[0.0]
    for e in turns
        if e > bounds[end] + 1.0e-14 && e < ETA_MAX
            push!(bounds, e)
        end
    end
    push!(bounds, ETA_MAX)

    branches = DensityBranch[]
    for i in 1:(length(bounds) - 1)
        lo = bounds[i]
        hi = bounds[i + 1]
        if _stiffness(c, 0.5 * (lo + hi)) > 0.0
            pl = _reduced_pressure(c, lo)
            ph = _reduced_pressure(c, hi)
            if isfinite(pl) && isfinite(ph) && ph > pl
                push!(branches, DensityBranch(lo, hi, pl, ph))
            end
        end
    end
    return branches
end

# Invert a single monotone branch using safeguarded Newton iteration.
# Retaining the point with the smallest residual is useful when the
# pressure changes by more than the tolerance in one floating-point ulp.
function _invert(c, branch::DensityBranch, target)
    if target < branch.pmin || target > branch.pmax
        return nothing
    end
    lo = branch.lo
    hi = branch.hi
    target == branch.pmin && return lo
    target == branch.pmax && return hi

    scaled = target * c.b
    e = 0.5 * (lo + hi)
    if lo == 0.0 && 0.0 < scaled < hi
        e = scaled
    end
    best = e
    besterr = Inf
    for iteration in 1:100
        f = e * _Z(c, e) - scaled
        isfinite(f) || return nothing
        if abs(f) < besterr
            best = e
            besterr = abs(f)
        end
        if abs(f) <= 4.0e-15 * abs(scaled) || f == 0.0
            return e
        end
        if f > 0.0
            hi = e
        else
            lo = e
        end
        mid = 0.5 * (lo + hi)
        (mid == lo || mid == hi) && break
        D = _stiffness(c, e)
        candidate = D > 0.0 ? e - f / D : mid
        if !(lo < candidate < hi) || candidate == e || iteration % 8 == 0
            candidate = mid
        end
        e = candidate
    end
    for endpoint in (lo, hi)
        err = abs(endpoint * _Z(c, endpoint) - scaled)
        if err < besterr
            best = endpoint
            besterr = err
        end
    end
    return _pressure_ok(c, best, target) ? best : nothing
end

function _roots(c, target)
    roots = Float64[]
    for branch in _branches(c)
        e = _invert(c, branch, target)
        if e !== nothing && e > 0.0 &&
           _stiffness(c, e) > 0.0 && _pressure_ok(c, e, target)
            push!(roots, e)
        end
    end
    return roots
end

function _first_root(c, target)
    for branch in _branches(c)
        e = _invert(c, branch, target)
        if e !== nothing && e > 0.0 && _stiffness(c, e) > 0.0 &&
           _pressure_ok(c, e, target)
            return e
        end
    end
    return nothing
end