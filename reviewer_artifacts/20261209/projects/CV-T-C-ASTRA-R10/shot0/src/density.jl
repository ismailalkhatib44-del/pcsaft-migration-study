# All density searches stay below the closest-packing bound.
# Spinodals divide the isotherm into monotone intervals. Roots are bracketed
# on those intervals and only positive-compressibility roots are retained.

function _bisect(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ArgumentError("root is not bracketed"))
    for iteration in 1:90
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return lo + 0.5 * (hi - lo)
end

function _spinodals(c)
    # Logarithmic coverage at low density and uniform coverage in the
    # liquid region; no fluid-specific critical constants are used.
    grid = vcat(
        [0.0],
        10.0 .^ collect(range(-14.0, -2.0; length=72)),
        collect(range(0.002, ETA_MAX; length=769)),
    )
    sort!(grid)
    unique!(grid)
    turns = Float64[]
    previous_eta = grid[1]
    previous_slope = _slope(c, previous_eta)
    for eta in grid[2:end]
        slope = _slope(c, eta)
        if isfinite(slope) && isfinite(previous_slope)
            if slope == 0.0
                push!(turns, eta)
            elseif previous_slope != 0.0 &&
                   signbit(slope) != signbit(previous_slope)
                root = _bisect(v -> _slope(c, v), previous_eta, eta)
                if isempty(turns) || abs(root - turns[end]) > 1.0e-12
                    push!(turns, root)
                end
            end
        end
        previous_eta = eta
        previous_slope = slope
    end
    return turns
end

function _solve_eta(c, target, lower, upper)
    lo = lower
    hi = upper
    flo = _q(c, lo) - target
    fhi = _q(c, hi) - target
    flo == 0.0 && return lo
    fhi == 0.0 && return hi

    eta = lo == 0.0 ? min(target, 0.5 * hi) : lo + 0.5 * (hi - lo)
    best = eta
    best_residual = Inf

    for iteration in 1:120
        f = _q(c, eta) - target
        if abs(f) < best_residual
            best = eta
            best_residual = abs(f)
        end
        abs(f) <= 1.0e-12 * target && return eta

        if signbit(f) == signbit(flo)
            lo = eta
            flo = f
        else
            hi = eta
            fhi = f
        end

        derivative = _slope(c, eta)
        candidate = eta - f / derivative
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = lo + 0.5 * (hi - lo)
        end
        if candidate == eta || candidate == lo || candidate == hi
            return best
        end
        eta = candidate
    end
    return best
end

function _density_roots(c, P, turns=_spinodals(c))
    target = P * c.factor / (R * c.T)
    isfinite(target) && target > 0.0 || return Float64[]
    cuts = vcat([0.0], turns, [ETA_MAX])
    roots = Float64[]

    for i in 1:(length(cuts) - 1)
        lo = cuts[i]
        hi = cuts[i + 1]
        flo = _q(c, lo) - target
        fhi = _q(c, hi) - target
        isfinite(flo) && isfinite(fhi) || continue
        if flo == 0.0
            eta = lo
        elseif fhi == 0.0
            eta = hi
        elseif signbit(flo) != signbit(fhi)
            eta = _solve_eta(c, target, lo, hi)
        else
            continue
        end

        if 0.0 < eta < ETA_LIMIT
            slope = _slope(c, eta)
            residual = abs(_q(c, eta) - target) / target
            if isfinite(slope) && slope > 0.0 &&
               isfinite(residual) && residual <= 2.0e-7
                if isempty(roots) ||
                   abs(eta - roots[end]) > 1.0e-8 * max(eta, roots[end])
                    push!(roots, eta)
                end
            end
        end
    end
    sort!(roots)
    return roots
end

function _select_eta(c, roots, phase)
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best_eta = first(roots)
    best_g = Inf
    for eta in roots
        Z = _z(c, eta)
        if Z > 0.0
            # Residual Gibbs energy at the common T, P, and composition.
            g = _a(c, eta) + Z - 1.0 - log(Z)
            if g < best_g
                best_eta = eta
                best_g = g
            end
        end
    end
    return best_eta
end