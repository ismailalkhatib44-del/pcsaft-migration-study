# Spinodals divide the density domain into monotone pressure intervals.
# Pressure is bracketed on each interval; an unbounded Newton step is
# never used to select a density branch.
const ROOT_GRID = vcat(
    [0.0],
    exp.(range(log(1.0e-12), log(0.02), length=96)),
    collect(range(0.02, ETA_SEARCH, length=641))[2:end]
)

function _bisect(f, left, right; ftol=0.0, rtol=1.0e-14, maxiter=220)
    lo, hi = Float64(left), Float64(right)
    flo, fhi = f(lo), f(hi)
    all(isfinite, (flo, fhi)) ||
        throw(ConvergenceError("Nonfinite value in a root bracket."))
    abs(flo) <= ftol && return lo
    abs(fhi) <= ftol && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ConvergenceError("Root is not bracketed."))
    for iteration in 1:maxiter
        mid = lo + (hi-lo)/2.0
        if mid == lo || mid == hi
            return abs(flo) <= abs(fhi) ? lo : hi
        end
        fm = f(mid)
        isfinite(fm) ||
            throw(ConvergenceError("Nonfinite value during root refinement."))
        abs(fm) <= ftol && return mid
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
        if hi-lo <= rtol*max(abs(lo), abs(hi), 1.0e-300)
            return abs(flo) <= abs(fhi) ? lo : hi
        end
    end
    throw(ConvergenceError("Bracketed root refinement exceeded its iteration limit."))
end

function _pressure_eta(c, eta)
    q = _at_eta(eta, c)
    return R*c.T*(eta/c.vol)*q.Z
end

function _dp_deta(c, eta)
    return imag(_pressure_eta(c, complex(eta, COMPLEX_STEP)))/COMPLEX_STEP
end

function _spinodals(c)
    isfinite(c.vol) && c.vol > 0.0 ||
        throw(ConvergenceError("Invalid molecular volume scale."))
    turning_points = Float64[]
    previous_eta = 0.0
    previous_slope = R*c.T/c.vol
    for eta in ROOT_GRID
        eta == 0.0 && continue
        slope = _dp_deta(c, eta)
        isfinite(slope) ||
            throw(ConvergenceError("Nonfinite isotherm derivative."))
        candidate = nothing
        if slope == 0.0
            candidate = eta
        elseif previous_slope != 0.0 &&
               signbit(slope) != signbit(previous_slope)
            candidate = _bisect(t -> _dp_deta(c, t), previous_eta, eta;
                                rtol=2.0e-13)
        end
        if candidate !== nothing && candidate > 0.0 &&
           candidate < ETA_SEARCH
            if isempty(turning_points) ||
               abs(candidate-turning_points[end]) > 1.0e-11
                push!(turning_points, candidate)
            end
        end
        previous_eta = eta
        previous_slope = slope
    end
    return turning_points
end

function _density_roots(c, P, turns)
    boundaries = vcat([0.0], turns, [ETA_SEARCH])
    candidates = Float64[]
    residual(eta) = _pressure_eta(c, eta) - P
    for i in 1:(length(boundaries)-1)
        lo, hi = boundaries[i], boundaries[i+1]
        fl, fh = residual(lo), residual(hi)
        all(isfinite, (fl, fh)) ||
            throw(ConvergenceError("Nonfinite pressure while finding density roots."))
        fl == 0.0 && push!(candidates, lo)
        fh == 0.0 && push!(candidates, hi)
        if fl != 0.0 && fh != 0.0 && signbit(fl) != signbit(fh)
            eta = _bisect(residual, lo, hi; ftol=1.0e-12*P)
            push!(candidates, eta)
        end
    end

    sort!(candidates)
    roots = Float64[]
    for eta in candidates
        eta > 0.0 || continue
        slope = _dp_deta(c, eta)
        slope > 0.0 && isfinite(slope) || continue
        rho = eta/c.vol
        q = _at_density(rho, c)
        calculated = rho*R*c.T*q.Z
        if q.Z > 0.0 && isfinite(calculated) &&
           abs(calculated-P) <= max(3.0e-5, 2.0e-8*P)
            if isempty(roots) || abs(rho-roots[end]) > 1.0e-9*max(rho, roots[end])
                push!(roots, rho)
            end
        end
    end
    return roots
end

function _root_values(c, P, rho)
    q = _at_density(rho, c)
    actual = rho*R*c.T*q.Z
    if !(q.Z > 0.0 && all(isfinite, (q.a, q.Z, actual)) &&
         abs(actual-P) <= max(3.0e-5, 2.0e-8*P))
        throw(ConvergenceError("Density root failed the final pressure check."))
    end
    return q
end

_gibbs_reduced(q) = q.a + q.Z - 1.0 - log(q.Z)

function _select_root(c, P, roots, phase)
    isempty(roots) &&
        throw(ConvergenceError("No mechanically stable density root was established in the physical packing-fraction interval."))
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best = first(roots)
    best_g = _gibbs_reduced(_root_values(c, P, best))
    for rho in roots
        g = _gibbs_reduced(_root_values(c, P, rho))
        if g < best_g
            best, best_g = rho, g
        end
    end
    return best
end

# For a pure fluid this is the saturation fugacity difference. For a fixed
# mixture composition it is only an initial pressure estimate for the
# subsequent component-wise bubble calculation.
function _saturation_gap(c, P, turns)
    roots = _density_roots(c, P, turns)
    length(roots) >= 2 || return nothing
    rhoV, rhoL = first(roots), last(roots)
    rhoL/rhoV > 1.0001 || return nothing
    qL = _root_values(c, P, rhoL)
    qV = _root_values(c, P, rhoV)
    return (gap=_gibbs_reduced(qL)-_gibbs_reduced(qV),
            P=P, rhoL=rhoL, rhoV=rhoV)
end

function _equal_g_pressure(c, turns)
    length(turns) >= 2 || return nothing
    pressures = [_pressure_eta(c, eta) for eta in turns]
    all(isfinite, pressures) || return nothing
    top = maximum(pressures)
    top > 0.0 || return nothing
    bottom = minimum(pressures)
    lo = max(top*1.0e-14, max(0.0, bottom)*(1.0+1.0e-9))
    hi = top*(1.0-1.0e-9)
    0.0 < lo < hi || return nothing
    previous = nothing

    for u in range(log(lo), log(hi), length=97)
        pressure = exp(u)
        current = _saturation_gap(c, pressure, turns)
        if current === nothing
            previous = nothing
            continue
        end
        abs(current.gap) <= 5.0e-11 && return current
        if previous !== nothing &&
           signbit(previous.gap) != signbit(current.gap)
            function gap_at_logp(v)
                result = _saturation_gap(c, exp(v), turns)
                result === nothing &&
                    throw(ConvergenceError("Distinct saturation roots disappeared during refinement."))
                return result.gap
            end
            try
                usat = _bisect(gap_at_logp, log(previous.P), log(current.P);
                               ftol=5.0e-12)
                return _saturation_gap(c, exp(usat), turns)
            catch err
                err isa ConvergenceError || rethrow()
                return nothing
            end
        end
        previous = current
    end
    return nothing
end