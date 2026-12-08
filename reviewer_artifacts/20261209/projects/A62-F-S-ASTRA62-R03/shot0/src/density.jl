# Density inversion is carried out in packing fraction. The ordinate
# of the isotherm is eta*Z = P*v/(RT). Locate its turning points
# before solving for any specified pressure.
@inline function _slope(c, eta)
    z = complex(eta, CS_STEP)
    return imag(_scaled_pressure(c, z)) / CS_STEP
end

function _stationary_eta(c, left, right)
    sl = _slope(c, left)
    sr = _slope(c, right)
    sl == 0.0 && return left
    sr == 0.0 && return right
    (sl < 0) != (sr < 0) ||
        error("Invalid bracket for an isotherm turning point")
    for iteration in 1:75
        mid = left + 0.5 * (right - left)
        (mid == left || mid == right) && break
        sm = _slope(c, mid)
        isfinite(sm) || error("Nonfinite isotherm derivative")
        sm == 0.0 && return mid
        if (sm < 0) == (sl < 0)
            left = mid
            sl = sm
        else
            right = mid
        end
    end
    return left + 0.5 * (right - left)
end

# A very narrow negative-slope interval near a critical point can
# fit between scan nodes. Refine sampled local minima of the slope.
function _minimum_slope(c, left, right)
    for iteration in 1:48
        a = left + (right - left) / 3
        b = right - (right - left) / 3
        if _slope(c, a) < _slope(c, b)
            right = b
        else
            left = a
        end
    end
    return 0.5 * (left + right)
end

function _branches(c)
    intervals = Tuple{Float64,Float64}[]
    cuts = Float64[0.0]
    nodes = 160
    ea = 0.0
    eb = 0.0
    sa = 1.0
    sb = 1.0
    for i in 1:nodes
        ec = MAX_ETA * (i / nodes)^2
        sc = _slope(c, ec)
        isfinite(sc) || error("Nonfinite PC-SAFT pressure derivative")
        if (sb < 0.0) != (sc < 0.0)
            push!(cuts, _stationary_eta(c, eb, ec))
        elseif i >= 2 && sa > sb && sc > sb && 0.0 <= sb < 0.1
            emin = _minimum_slope(c, ea, ec)
            if _slope(c, emin) < 0.0
                push!(cuts, _stationary_eta(c, ea, emin))
                push!(cuts, _stationary_eta(c, emin, ec))
            end
        end
        ea, eb = eb, ec
        sa, sb = sb, sc
    end
    push!(cuts, MAX_ETA)

    # Only mechanically stable portions of the isotherm are candidates.
    for j in 1:(length(cuts) - 1)
        lo = cuts[j]
        hi = cuts[j + 1]
        if hi > lo && _slope(c, 0.5 * (lo + hi)) > 0.0
            push!(intervals, (lo, hi))
        end
    end
    return intervals
end

# Invert an increasing branch. The pressure argument b is P/(RT),
# in mol/m^3. A zero pressure is used internally for liquid initialization.
function _invert(c, branch, b)
    lo, hi = branch
    target = b * c.v
    flo = _scaled_pressure(c, lo) - target
    fhi = _scaled_pressure(c, hi) - target
    if !(isfinite(flo) && isfinite(fhi)) || flo > 0.0 || fhi < 0.0
        return nothing
    end
    flo == 0.0 && return lo
    fhi == 0.0 && return hi

    # An ideal-gas-based bracket avoids a loss of relative accuracy
    # at extremely small vapor pressures.
    if lo == 0.0 && 0.0 < 2 * target < hi
        trial = 2 * target
        ft = _scaled_pressure(c, trial) - target
        if ft >= 0.0
            hi = trial
            fhi = ft
        end
    end

    for iteration in 1:110
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && break
        fm = _scaled_pressure(c, mid) - target
        isfinite(fm) || error("Nonfinite pressure during density inversion")
        if fm == 0.0
            return mid
        elseif fm < 0.0
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end

    eta = abs(flo) < abs(fhi) ? lo : hi
    residual = min(abs(flo), abs(fhi))
    # Account for cancellation between repulsion and dispersion in
    # nearly incompressible liquids at low pressure.
    tol = 2.0e-11 * abs(target) + 2.0e-12 * eta * (1 + c.m)
    return residual <= tol ? eta : nothing
end

function _density_root(c, b, phase)
    candidates = Float64[]
    for branch in _branches(c)
        eta = _invert(c, branch, b)
        if eta !== nothing && eta > 0.0
            push!(candidates, eta)
        end
    end
    isempty(candidates) &&
        error("No mechanically stable density root in the physical packing range")

    if phase == "vapor"
        return first(candidates)
    elseif phase == "liquid"
        return last(candidates)
    end

    # All roots have the same T, P and composition. Their ideal-gas
    # Gibbs energy is common, so A.50 determines their relative stability.
    best = first(candidates)
    gbest = Inf
    for eta in candidates
        z = b * c.v / eta
        g = _ares(c, eta) + (z - 1) - log(z)
        if isfinite(g) && g < gbest
            best = eta
            gbest = g
        end
    end
    isfinite(gbest) || error("Unable to compare density-root Gibbs energies")
    return best
end