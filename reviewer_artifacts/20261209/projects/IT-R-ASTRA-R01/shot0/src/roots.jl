# Homogeneous fluid roots are searched below eta=0.99. Separating the
# isotherm at spinodals prevents Newton iterations from jumping branches.
const ETA_MAX = 0.99

function _bisect_scalar(f, lo, hi; iterations=80)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) || error("nonfinite root bracket")
    flo == 0 && return lo
    fhi == 0 && return hi
    signbit(flo) != signbit(fhi) || error("root is not bracketed")
    for _ in 1:iterations
        mid = (lo + hi) / 2
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        isfinite(fm) || error("nonfinite root iteration")
        fm == 0 && return mid
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    return (lo + hi) / 2
end

function _branches(c)
    grid = sort!(unique!(vcat(
        [0.0],
        exp.(range(log(1e-13), log(0.05); length=100)),
        collect(range(0.0, ETA_MAX; length=801))
    )))
    turns = Float64[]
    previous_eta = grid[1]
    previous_slope = _slope(c, previous_eta)
    isfinite(previous_slope) || error("nonfinite isotherm derivative")

    for e in grid[2:end]
        s = _slope(c, e)
        isfinite(s) || error("nonfinite isotherm derivative")
        if s == 0
            push!(turns, e)
        elseif previous_slope != 0 && signbit(s) != signbit(previous_slope)
            push!(turns, _bisect_scalar(t -> _slope(c, t), previous_eta, e))
        end
        previous_eta, previous_slope = e, s
    end

    boundaries = sort!(unique!(vcat([0.0], turns, [ETA_MAX])))
    branches = Tuple{Float64,Float64}[]
    for k in 1:(length(boundaries) - 1)
        lo, hi = boundaries[k], boundaries[k + 1]
        if hi > lo && _slope(c, (lo + hi)/2) > 0
            push!(branches, (lo, hi))
        end
    end
    return branches
end

function _root_on_branch(c, P, lo, hi)
    flo = _pressure(c, lo) - P
    fhi = _pressure(c, hi) - P
    flo <= 0 && fhi >= 0 || return nothing
    eta = clamp(P / c.scale, lo, hi)
    (eta <= lo || eta >= hi) && (eta = (lo + hi)/2)
    tolerance = max(1e-7, P*1e-11)

    for _ in 1:110
        f = _pressure(c, eta) - P
        isfinite(f) || return nothing
        abs(f) <= tolerance && return eta
        if f > 0
            hi = eta
        else
            lo = eta
        end
        midpoint = (lo + hi) / 2
        (midpoint == lo || midpoint == hi) && break
        derivative = c.scale * _slope(c, eta)
        trial = eta - f/derivative
        # Keep progress even on very flat regions beside a spinodal.
        if !isfinite(trial) || trial <= lo || trial >= hi
            eta = midpoint
        else
            eta = trial
        end
    end

    candidates = (lo, eta, hi)
    errors = map(e -> abs(_pressure(c, e) - P), candidates)
    best = candidates[argmin(errors)]
    return minimum(errors) <= max(1e-3, 2e-8*P) ? best : nothing
end

function _etas(c, P, branches)
    roots = Float64[]
    for (lo, hi) in branches
        pl = _pressure(c, lo)
        ph = _pressure(c, hi)
        if pl <= P <= ph
            root = _root_on_branch(c, P, lo, hi)
            if root !== nothing && root > 0 && _slope(c, root) > 0
                if isempty(roots) || abs(root - roots[end]) > 1e-10*max(root, 1e-6)
                    push!(roots, root)
                end
            end
        end
    end
    return roots
end

# Pure-fluid saturation, also valid when the mixture composition is an
# endpoint. Equality of Gibbs energies is solved only between distinct roots.
function _saturation(c, branches=_branches(c))
    length(branches) >= 2 || return nothing
    vapor = first(branches)
    liquid = last(branches)
    upper = _pressure(c, vapor[2])
    lower = max(0.0, _pressure(c, liquid[1]))
    isfinite(upper) && upper > lower && upper > 0 || return nothing

    plo = max(upper*1e-12, lower + max(upper*1e-10, lower*1e-9))
    phi = upper * (1 - 1e-10)
    plo < phi || return nothing

    function at_pressure(P)
        ev = _root_on_branch(c, P, vapor[1], vapor[2])
        el = _root_on_branch(c, P, liquid[1], liquid[2])
        (ev === nothing || el === nothing || el <= ev*(1 + 1e-6)) && return nothing
        return (_gibbs(c, el) - _gibbs(c, ev), el, ev)
    end

    # A log-pressure scan also avoids assuming that rounded spinodal
    # endpoint evaluations provide a valid fugacity bracket.
    last_logp = NaN
    last_f = NaN
    bracket = nothing
    for lp in range(log(plo), log(phi); length=65)
        out = at_pressure(exp(lp))
        out === nothing && continue
        f = out[1]
        isfinite(f) || continue
        if abs(f) < 1e-11
            return (P=exp(lp), el=out[2], ev=out[3])
        end
        if isfinite(last_f) && signbit(f) != signbit(last_f)
            bracket = (last_logp, lp)
            break
        end
        last_logp, last_f = lp, f
    end
    bracket === nothing && return nothing
    lo, hi = bracket
    flo = at_pressure(exp(lo))[1]
    for _ in 1:80
        lp = (lo + hi)/2
        out = at_pressure(exp(lp))
        out === nothing && return nothing
        f = out[1]
        if abs(f) < 2e-10 || hi - lo < 2e-12
            return (P=exp(lp), el=out[2], ev=out[3])
        end
        if signbit(f) == signbit(flo)
            lo, flo = lp, f
        else
            hi = lp
        end
    end
    return nothing
end