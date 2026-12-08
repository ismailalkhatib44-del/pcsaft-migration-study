# Pressure divided by RT has units of mol/m^3.
@inline function _scaled_pressure(q, t)
    return t * _compressibility(q, t) / q.pack
end

# d(P/RT)/d(rho_mol_m3) = d(eta*Z)/deta.
@inline function _slope(q, t)
    tc = complex(t, CS_STEP)
    return imag(tc * _compressibility(q, tc)) / CS_STEP
end

struct DensityBranch
    lo::Float64
    hi::Float64
    pmin::Float64
    pmax::Float64
end

function _bisect(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) ||
        error("Nonfinite value at a root bracket")
    iszero(flo) && return lo
    iszero(fhi) && return hi
    signbit(flo) != signbit(fhi) ||
        error("Root is not bracketed")

    for iteration in 1:160
        mid = lo + (hi - lo) * 0.5
        if mid == lo || mid == hi
            return abs(flo) <= abs(fhi) ? lo : hi
        end
        fm = f(mid)
        isfinite(fm) || error("Nonfinite value during root refinement")
        iszero(fm) && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    error("Bracketed root refinement exceeded its iteration limit")
end

# Locate a local extremum of the pressure slope. Refining extrema helps
# resolve a narrow pair of spinodals close to a critical temperature.
function _slope_extremum(q, lo, hi, direction)
    r = (sqrt(5.0) - 1.0) / 2.0
    a = hi - r * (hi - lo)
    b = lo + r * (hi - lo)
    fa = direction * _slope(q, a)
    fb = direction * _slope(q, b)
    for iteration in 1:48
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - r * (hi - lo)
            fa = direction * _slope(q, a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + r * (hi - lo)
            fb = direction * _slope(q, b)
        end
    end
    return 0.5 * (lo + hi)
end

# Partition the physical packing interval into mechanically stable branches.
function _branches(q)
    isfinite(q.pack) && q.pack > 0.0 ||
        error("Invalid density conversion factor")

    ngrid = 320
    grid = [ETA_MAX * (i / ngrid)^2 for i in 0:ngrid]
    slopes = [_slope(q, t) for t in grid]
    all(isfinite, slopes) || error("Nonfinite pressure derivative")

    extra = Float64[]
    for i in 2:ngrid
        left = slopes[i - 1]
        center = slopes[i]
        right = slopes[i + 1]
        if center > 0.0 && center <= left && center < right
            t = _slope_extremum(q, grid[i - 1], grid[i + 1], 1.0)
            _slope(q, t) < 0.0 && push!(extra, t)
        elseif center < 0.0 && center >= left && center > right
            t = _slope_extremum(q, grid[i - 1], grid[i + 1], -1.0)
            _slope(q, t) > 0.0 && push!(extra, t)
        end
    end
    if !isempty(extra)
        append!(grid, extra)
        sort!(grid)
        slopes = [_slope(q, t) for t in grid]
    end

    knots = Float64[0.0]
    for i in 1:(length(grid) - 1)
        f1 = slopes[i]
        f2 = slopes[i + 1]
        if iszero(f1)
            grid[i] > 0.0 && push!(knots, grid[i])
        elseif !iszero(f2) && signbit(f1) != signbit(f2)
            t = _bisect(u -> _slope(q, u), grid[i], grid[i + 1])
            push!(knots, t)
        end
    end
    push!(knots, ETA_MAX)
    sort!(unique!(knots))

    result = DensityBranch[]
    for i in 1:(length(knots) - 1)
        lo = knots[i]
        hi = knots[i + 1]
        hi > lo || continue
        if _slope(q, 0.5 * (lo + hi)) > 0.0
            pmin = _scaled_pressure(q, lo)
            pmax = _scaled_pressure(q, hi)
            if isfinite(pmin) && isfinite(pmax) && pmax > pmin
                push!(result, DensityBranch(lo, hi, pmin, pmax))
            end
        end
    end
    isempty(result) && error("No mechanically stable density interval found")
    return result
end

# Invert an increasing pressure branch. A small ideal-gas bracket gives
# relative accuracy even at extremely low vapor pressures.
function _density_on_branch(q, branch::DensityBranch, target)
    branch.pmin <= target <= branch.pmax ||
        error("Pressure is outside the selected density branch")
    lo = branch.lo
    hi = branch.hi
    if iszero(lo) && target > 0.0
        trial = 2.0 * target * q.pack
        if lo < trial < hi && _scaled_pressure(q, trial) >= target
            hi = trial
        end
    end

    t = _bisect(u -> _scaled_pressure(q, u) - target, lo, hi)
    rho = t / q.pack
    isfinite(rho) && rho > 0.0 ||
        error("Density inversion did not produce a positive density")

    z = _compressibility(q, t)
    ztarget = target / rho
    # The absolute part accounts for cancellation of the repulsive and
    # attractive contributions to Z in liquids at low pressure.
    abs(z - ztarget) <= 5.0e-11 * max(1.0, abs(ztarget), q.mbar) ||
        error("Density inversion failed its pressure residual check")
    return rho
end

function _select_density(q, target, phase)
    candidates = Float64[]
    for branch in _branches(q)
        if branch.pmin <= target <= branch.pmax
            rho = _density_on_branch(q, branch, target)
            push!(candidates, rho)
        end
    end
    isempty(candidates) &&
        error("No physical density root at the requested pressure and temperature")
    sort!(candidates)
    phase == "vapor" && return first(candidates)
    phase == "liquid" && return last(candidates)
    length(candidates) == 1 && return candidates[1]

    # The ideal Gibbs energy is common to all roots at the same T, P and x.
    # A.50 therefore gives the homogeneous phase selection directly.
    best_rho = candidates[1]
    best_g = Inf
    for rho in candidates
        z = target / rho
        g = _helmholtz(q, q.pack * rho) + z - 1.0 - log(z)
        if g < best_g
            best_g = g
            best_rho = rho
        end
    end
    isfinite(best_g) || error("Could not compare the Gibbs energies of the roots")
    return best_rho
end