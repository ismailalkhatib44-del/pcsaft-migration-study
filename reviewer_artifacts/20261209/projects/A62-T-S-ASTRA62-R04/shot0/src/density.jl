# Pressure divided by RT, in mol/m^3.
@inline _reduced_pressure(s, eta) = (eta / s.q) * (1.0 + _zres(s, eta))

struct DensityBranch
    lo::Float64
    hi::Float64
    pmin::Float64
    pmax::Float64
end

function _turning_point(s, left, right)
    positive = _stiffness(s, left) >= 0.0
    for _ in 1:75
        mid = 0.5 * (left + right)
        (mid == left || mid == right) && break
        if (_stiffness(s, mid) >= 0.0) == positive
            left = mid
        else
            right = mid
        end
    end
    return 0.5 * (left + right)
end

# Refine a sampled local extremum of stiffness. This catches pairs of
# spinodals separated by less than one scan interval near a critical point.
function _slope_extremum(s, left, right, direction)
    for _ in 1:48
        a = (2.0 * left + right) / 3.0
        b = (left + 2.0 * right) / 3.0
        if direction * _stiffness(s, a) <= direction * _stiffness(s, b)
            right = b
        else
            left = a
        end
    end
    return 0.5 * (left + right)
end

# Split the admissible density range into mechanically stable intervals.
# A quadratic grid improves resolution on the low-density side.
function _branches(s)
    isfinite(s.q) && s.q > 0.0 ||
        error("invalid molecular packing volume")
    ngrid = 448
    grid = Vector{Float64}(undef, ngrid + 1)
    slopes = similar(grid)
    for j in 0:ngrid
        e = ETA_MAX * (j / ngrid)^2
        grid[j + 1] = e
        slopes[j + 1] = _stiffness(s, e)
    end
    all(isfinite, slopes) ||
        error("nonfinite pressure derivative during density search")

    turns = Float64[]
    for j in 1:ngrid
        left, right = grid[j], grid[j + 1]
        if (slopes[j] >= 0.0) != (slopes[j + 1] >= 0.0)
            push!(turns, _turning_point(s, left, right))
        end
    end

    for j in 2:ngrid
        a, b, c = slopes[j - 1], slopes[j], slopes[j + 1]
        direction = 0.0
        if a > 0.0 && b > 0.0 && c > 0.0 && b <= a && b < c
            direction = 1.0
        elseif a < 0.0 && b < 0.0 && c < 0.0 && b >= a && b > c
            direction = -1.0
        end
        if direction != 0.0
            e = _slope_extremum(s, grid[j - 1], grid[j + 1], direction)
            if direction * _stiffness(s, e) < 0.0
                push!(turns, _turning_point(s, grid[j - 1], e))
                push!(turns, _turning_point(s, e, grid[j + 1]))
            end
        end
    end

    sort!(turns)
    bounds = Float64[0.0]
    for e in turns
        if e > bounds[end] + 8.0 * eps(Float64) && e < ETA_MAX
            push!(bounds, e)
        end
    end
    push!(bounds, ETA_MAX)
    result = DensityBranch[]
    for j in 1:(length(bounds) - 1)
        lo, hi = bounds[j], bounds[j + 1]
        if _stiffness(s, 0.5 * (lo + hi)) > 0.0
            pmin = _reduced_pressure(s, lo)
            pmax = _reduced_pressure(s, hi)
            if isfinite(pmin) && isfinite(pmax) && pmax > pmin
                push!(result, DensityBranch(lo, hi, pmin, pmax))
            end
        end
    end
    isempty(result) && error("no mechanically stable density interval found")
    return result
end

# Bracketed inversion on one increasing pressure interval.
# A Newton proposal is accepted only inside the current bracket.
function _invert(s, branch::DensityBranch, target)
    lo, hi = branch.lo, branch.hi
    branch.pmin <= target <= branch.pmax ||
        throw(DomainError(target, "pressure outside density branch"))
    target == branch.pmin && return lo
    target == branch.pmax && return hi

    if lo == 0.0
        trial = 2.0 * s.q * target
        if 0.0 < trial < hi && _reduced_pressure(s, trial) >= target
            hi = trial
        end
    end

    eta = 0.5 * (lo + hi)
    best = eta
    best_error = Inf
    for _ in 1:100
        f = _reduced_pressure(s, eta) - target
        isfinite(f) || error("nonfinite pressure during density inversion")
        if abs(f) < best_error
            best = eta
            best_error = abs(f)
        end
        f == 0.0 && return eta
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        mid = 0.5 * (lo + hi)
        (mid == lo || mid == hi) && break
        slope = _stiffness(s, eta)
        proposal = slope > 0.0 ? eta - f * s.q / slope : mid
        width = hi - lo
        if lo + 0.05 * width < proposal < hi - 0.05 * width
            eta = proposal
        else
            eta = mid
        end
    end

    for e in (lo, hi)
        err = abs(_reduced_pressure(s, e) - target)
        if err < best_error
            best, best_error = e, err
        end
    end
    return best
end

function _check_root(s, eta, target)
    rho = eta / s.q
    err = abs(_reduced_pressure(s, eta) - target)
    # Dense low-pressure roots involve cancellation between repulsion
    # and dispersion. Include a tolerance for their floating-point scale.
    tol = 2.0e-10 * target + 3.0e-12 * rho
    if !(isfinite(rho) && rho > 0.0 && isfinite(err) && err <= tol)
        error("density inversion failed pressure closure")
    end
    return nothing
end

function _select_root(s, target, phase)
    isfinite(target) && target > 0.0 ||
        throw(DomainError(target, "invalid reduced pressure"))
    candidates = Float64[]
    for branch in _branches(s)
        if branch.pmin <= target <= branch.pmax
            eta = _invert(s, branch, target)
            _check_root(s, eta, target)
            push!(candidates, eta)
        end
    end
    isempty(candidates) &&
        error("no physical density root at the requested pressure")
    if phase == "vapor"
        return first(candidates)
    elseif phase == "liquid"
        return last(candidates)
    end

    # At common T, P and composition the ideal-gas Gibbs term is shared.
    best = candidates[1]
    minimum_g = Inf
    for eta in candidates
        Z = target * s.q / eta
        g = _ares(s, eta) + _zres(s, eta) - log(Z)
        if g < minimum_g
            minimum_g = g
            best = eta
        end
    end
    isfinite(minimum_g) || error("unable to compare Gibbs energies")
    return best
end