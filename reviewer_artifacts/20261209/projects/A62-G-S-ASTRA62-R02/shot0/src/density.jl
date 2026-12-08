# Isotherms are partitioned at mechanical spinodals. Only intervals of
# increasing pressure are candidates for homogeneous phase selection.
struct Branch
    lo::Float64
    hi::Float64
    plo::Float64
    phi::Float64
end

@inline _slope(mix, eta) = _mechanics(mix, eta).D
@inline _scaled_pressure(mix, eta) = eta*_mechanics(mix, eta).Z

function _spinodal(mix, lo, hi)
    flo = _slope(mix, lo)
    flo == 0.0 && return lo
    for iteration in 1:65
        mid = lo + 0.5*(hi-lo)
        fm = _slope(mix, mid)
        if fm == 0.0 || hi-lo <= 8.0*eps(Float64)*max(mid, 1.0e-5)
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return lo + 0.5*(hi-lo)
end

# Refine a sampled minimum to detect a narrow negative-slope interval
# near a critical isotherm, even when both adjacent samples are positive.
function _minimum_slope(mix, lo, hi)
    for iteration in 1:42
        a = lo + (hi-lo)/3.0
        b = hi - (hi-lo)/3.0
        if _slope(mix, a) < _slope(mix, b)
            hi = b
        else
            lo = a
        end
    end
    mid = 0.5*(lo+hi)
    return mid, _slope(mix, mid)
end

function _branches(mix)
    cuts = Float64[0.0]
    count = 192
    prev2 = 0.0
    prev = 0.0
    dprev2 = 1.0
    dprev = 1.0

    for i in 1:count
        eta = ETA_MAX*(i/count)^2
        d = _slope(mix, eta)
        isfinite(d) || error("nonfinite isotherm derivative")

        if dprev == 0.0
            push!(cuts, prev)
        elseif d != 0.0 && signbit(dprev) != signbit(d)
            push!(cuts, _spinodal(mix, prev, eta))
        end

        if i >= 2 && dprev2 > 0.0 && d > 0.0 &&
           0.0 < dprev < 0.05 && dprev < dprev2 && dprev <= d
            emin, dmin = _minimum_slope(mix, prev2, eta)
            if dmin < 0.0
                push!(cuts, _spinodal(mix, prev2, emin))
                push!(cuts, _spinodal(mix, emin, eta))
            end
        end
        prev2, prev = prev, eta
        dprev2, dprev = dprev, d
    end

    push!(cuts, ETA_MAX)
    sort!(cuts)
    branches = Branch[]
    for i in 1:(length(cuts)-1)
        lo, hi = cuts[i], cuts[i+1]
        hi-lo > 1.0e-14 || continue
        _slope(mix, 0.5*(lo+hi)) > 0.0 || continue
        pl = _scaled_pressure(mix, lo)
        ph = _scaled_pressure(mix, hi)
        isfinite(pl) && isfinite(ph) && ph > pl || continue
        push!(branches, Branch(lo, hi, pl, ph))
    end
    return branches
end

# Solve eta*Z = target using safeguarded Newton steps. The target equals
# P*PACK*M3/(RT), so its derivative with respect to eta is simply D.
function _solve_branch(mix, branch::Branch, target)
    if !(isfinite(target) && target > 0.0 &&
         branch.plo <= target <= branch.phi)
        return NaN
    end

    lo, hi = branch.lo, branch.hi
    if lo == 0.0
        eta = min(target, 0.8*hi)
    else
        frac = (target-branch.plo)/(branch.phi-branch.plo)
        eta = lo + (hi-lo)*clamp(frac, 0.05, 0.95)
    end

    best = eta
    besterr = Inf
    for iteration in 1:100
        p = _mechanics(mix, eta)
        residual = eta*p.Z-target
        err = abs(residual)
        if err < besterr
            best, besterr = eta, err
        end
        if err <= 3.0e-13*target
            return eta
        end
        if residual > 0.0
            hi = eta
        else
            lo = eta
        end

        if hi-lo <= 4.0*eps(Float64)*max(abs(eta), 1.0e-18)
            break
        end
        candidate = eta - residual/p.D
        if !(isfinite(candidate) && p.D > 0.0 && lo < candidate < hi)
            candidate = lo + 0.5*(hi-lo)
        end
        if candidate == eta
            break
        end
        eta = candidate
    end

    # Dense, very low-pressure solutions encounter cancellation in Z.
    # Allow a small absolute roundoff floor in reduced pressure.
    if besterr <= max(1.0e-10*target, 3.0e-13*best)
        return best
    end
    return NaN
end

function _roots(mix, branches, target)
    roots = Float64[]
    for branch in branches
        eta = _solve_branch(mix, branch, target)
        isfinite(eta) || continue
        p = _mechanics(mix, eta)
        if p.D > 0.0 && isfinite(p.a) && eta > 0.0
            if isempty(roots) || abs(eta-roots[end]) > 1.0e-11*eta
                push!(roots, eta)
            end
        end
    end
    return roots
end

function _density(mix, T, P, phase)
    target = P*(PACK*mix.M3)/(R*T)
    branches = _branches(mix)
    roots = _roots(mix, branches, target)
    isempty(roots) && error("no mechanically stable density root at the requested pressure")

    if phase == "vapor"
        eta = first(roots)
    elseif phase == "liquid"
        eta = last(roots)
    else
        # A.50 compares homogeneous Gibbs energies at common T, P and x.
        eta = first(roots)
        minimum_g = Inf
        for e in roots
            z = target/e
            a = _mechanics(mix, e).a
            g = a + z - 1.0 - log(z)
            if g < minimum_g
                minimum_g = g
                eta = e
            end
        end
    end

    rho = eta/(PACK*mix.M3)
    z = target/eta
    isfinite(rho) && rho > 0.0 && isfinite(z) && z > 0.0 ||
        error("invalid result from density iteration")
    return rho, z
end