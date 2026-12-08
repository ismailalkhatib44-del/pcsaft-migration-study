# A sign-preserving bracket solver. The final endpoint is selected using
# the smaller absolute equation residual.
function _bisect(f, left, right, fl, fr)
    isfinite(fl) && isfinite(fr) ||
        error("Nonfinite root bracket")
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) != signbit(fr) ||
        error("Root is not bracketed")
    for iteration in 1:120
        mid = left + 0.5 * (right - left)
        (mid == left || mid == right) && break
        fm = f(mid)
        isfinite(fm) || error("Nonfinite equation value in root solver")
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fl)
            left, fl = mid, fm
        else
            right, fr = mid, fm
        end
    end
    return abs(fl) <= abs(fr) ? left : right
end

# Refine a local extremum of the stiffness. This detects narrow
# spinodal intervals that have no negative point on the initial grid.
function _extremum(c, a, b, direction)
    for iteration in 1:45
        h = (b - a) / 3.0
        u = a + h
        v = b - h
        if direction * _stiffness(c, u) < direction * _stiffness(c, v)
            b = v
        else
            a = u
        end
    end
    e = 0.5 * (a + b)
    return e, _stiffness(c, e)
end

# Return increasing-pressure intervals in order of increasing density.
# Each interval is bounded by a spinodal or a physical packing limit.
function _branches(c)
    ngrid = 256
    samples = Vector{Tuple{Float64,Float64}}(undef, ngrid + 1)
    for i in 0:ngrid
        eta = ETA_MAX * (i / ngrid)^2
        s = _stiffness(c, eta)
        isfinite(s) || error("Nonfinite PC-SAFT pressure derivative")
        samples[i + 1] = (eta, s)
    end

    extra = Tuple{Float64,Float64}[]
    for i in 2:ngrid
        a, sa = samples[i - 1]
        _, sm = samples[i]
        b, sb = samples[i + 1]
        if sa > 0.0 && sm >= 0.0 && sb > 0.0 &&
           sm <= sa && sm < sb && sm < 0.05
            e, s = _extremum(c, a, b, 1.0)
            s < 0.0 && push!(extra, (e, s))
        elseif sa < 0.0 && sm <= 0.0 && sb < 0.0 &&
               sm >= sa && sm > sb && sm > -0.05
            e, s = _extremum(c, a, b, -1.0)
            s > 0.0 && push!(extra, (e, s))
        end
    end
    if !isempty(extra)
        append!(samples, extra)
        sort!(samples; by=first)
    end

    intervals = Tuple{Float64,Float64}[]
    start = 0.0
    previous_eta, previous_s = samples[1]
    increasing = previous_s > 0.0
    for i in 2:length(samples)
        eta, s = samples[i]
        if (s > 0.0) != increasing
            turning = _bisect(z -> _stiffness(c, z),
                              previous_eta, eta, previous_s, s)
            if increasing
                turning > start && push!(intervals, (start, turning))
            else
                start = turning
            end
            increasing = s > 0.0
        end
        previous_eta, previous_s = eta, s
    end
    if increasing && start < ETA_MAX
        push!(intervals, (start, ETA_MAX))
    end
    isempty(intervals) && error("No mechanically stable density interval")
    return intervals
end

# pr is pressure divided by RT, in mol/m^3.
@inline function _pressure_limits(c, branch)
    lo, hi = branch
    return _eta_pressure(c, lo) / c.volume,
           _eta_pressure(c, hi) / c.volume
end

function _density_root(c, branch, pr)
    lo, hi = branch
    target = pr * c.volume
    (isfinite(target) && target > 0.0) || return nothing
    f(z) = _eta_pressure(c, z) - target
    fl = f(lo)
    fh = f(hi)
    (isfinite(fl) && isfinite(fh) && fl <= 0.0 && fh >= 0.0) ||
        return nothing

    # Tighten the dilute bracket using the ideal-gas estimate.
    if lo == 0.0 && 2.0 * target < hi
        trial = 2.0 * target
        ft = f(trial)
        if ft >= 0.0
            hi, fh = trial, ft
        end
    end
    eta = _bisect(f, lo, hi, fl, fh)
    eta > 0.0 || return nothing
    err = abs(f(eta))
    err <= 5.0e-11 * target + 2.0e-13 * eta || return nothing
    return eta
end

function _select_root(c, pr, phase)
    roots = Float64[]
    for interval in _branches(c)
        eta = _density_root(c, interval, pr)
        if eta !== nothing && _stiffness(c, eta) >= -1.0e-10
            push!(roots, eta)
        end
    end
    isempty(roots) &&
        error("No physical density root for the specified pressure and temperature")
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    # At common T, P and composition the ideal-gas Gibbs contribution
    # is shared by all roots. Compare A.50 for homogeneous stability.
    best_eta = first(roots)
    best_g = Inf
    for eta in roots
        z = pr * c.volume / eta
        g = _helmholtz(c, eta) + z - 1.0 - log(z)
        if isfinite(g) && g < best_g
            best_eta, best_g = eta, g
        end
    end
    isfinite(best_g) || error("Could not compare density-root Gibbs energies")
    return best_eta
end