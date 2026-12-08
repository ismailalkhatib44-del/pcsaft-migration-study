function _opposite(a, b)
    return signbit(a) != signbit(b)
end

function _bisect(f, lo, hi; rtol=2.0e-13, maxiter=160)
    fl = f(lo)
    fh = f(hi)
    isfinite(fl) && isfinite(fh) ||
        error("nonfinite value while bracketing a root")
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    _opposite(fl, fh) || error("root is not bracketed")
    for iteration in 1:maxiter
        mid = lo + (hi - lo) / 2.0
        fm = f(mid)
        isfinite(fm) || error("nonfinite value during root refinement")
        fm == 0.0 && return mid
        if hi - lo <= rtol * max(abs(mid), 1.0e-12) ||
           mid == lo || mid == hi
            return mid
        end
        if _opposite(fl, fm)
            hi = mid
            fh = fm
        else
            lo = mid
            fl = fm
        end
    end
    error("scalar root refinement did not converge")
end

function _pressure_eta(eta, ctx, T)
    rho = eta / ctx.c3
    return rho * R * T * _core(rho, ctx).Z
end

function _slope_eta(eta, ctx, T)
    h = 1.0e-20
    return imag(_pressure_eta(complex(eta, h), ctx, T)) / h
end

function _unique_roots(values)
    sort!(values)
    result = Float64[]
    for v in values
        if isempty(result) ||
           abs(v - result[end]) > 2.0e-10 * max(abs(v), abs(result[end]), 1.0e-14)
            push!(result, v)
        end
    end
    return result
end

function _minimum_scalar(f, lo, hi)
    golden = (sqrt(5.0) - 1.0) / 2.0
    a = hi - golden * (hi - lo)
    b = lo + golden * (hi - lo)
    fa = f(a)
    fb = f(b)
    for iteration in 1:64
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - golden * (hi - lo)
            fa = f(a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + golden * (hi - lo)
            fb = f(b)
        end
    end
    point = (lo + hi) / 2.0
    return point, f(point)
end

# Locate extrema first, then bracket density roots on monotonic branches.
# The logarithmic grid resolves dilute roots; local minimum refinement helps
# resolve a narrow pair of spinodals close to a critical temperature.
function _spinodals(ctx, T)
    logarithmic = exp.(range(log(1.0e-14), log(0.02); length=80))
    linear = collect(range(0.0001, ETA_MAX; length=701))
    grid = unique!(sort!(vcat([0.0], logarithmic, linear)))
    slopes = [_slope_eta(e, ctx, T) for e in grid]
    all(isfinite, slopes) ||
        error("nonfinite pressure derivative while searching density branches")
    found = Float64[]
    f = e -> _slope_eta(e, ctx, T)
    for j in 1:(length(grid) - 1)
        if slopes[j] == 0.0 && grid[j] > 0.0
            push!(found, grid[j])
        elseif _opposite(slopes[j], slopes[j + 1])
            push!(found, _bisect(f, grid[j], grid[j + 1]))
        end
    end
    for j in 2:(length(grid) - 1)
        if slopes[j] > 0.0 && slopes[j - 1] > slopes[j] &&
           slopes[j + 1] > slopes[j]
            e, slope = _minimum_scalar(f, grid[j - 1], grid[j + 1])
            if slope < 0.0
                push!(found, _bisect(f, grid[j - 1], e))
                push!(found, _bisect(f, e, grid[j + 1]))
            end
        end
    end
    return _unique_roots(found)
end

function _etas_at_pressure(ctx, T, P, spins)
    boundaries = vcat([0.0], spins, [ETA_MAX])
    candidates = Float64[]
    f = e -> _pressure_eta(e, ctx, T) - P
    for j in 1:(length(boundaries) - 1)
        lo = boundaries[j]
        hi = boundaries[j + 1]
        fl = f(lo)
        fh = f(hi)
        isfinite(fl) && isfinite(fh) ||
            error("nonfinite pressure while searching density roots")
        fl == 0.0 && lo > 0.0 && push!(candidates, lo)
        fh == 0.0 && hi < ETA_MAX && push!(candidates, hi)
        if _opposite(fl, fh)
            e = _bisect(f, lo, hi)
            0.0 < e < ETA_MAX && push!(candidates, e)
        end
    end
    candidates = _unique_roots(candidates)
    return [e for e in candidates if _slope_eta(e, ctx, T) >= 0.0]
end

# Pure-component coexistence at a fixed composition with only one active
# component. No empirical critical properties or vapor-pressure tables enter.
function _pure_saturation(ctx, T, spins=_spinodals(ctx, T))
    length(spins) >= 2 || return nothing
    pmax = _pressure_eta(first(spins), ctx, T)
    pmin = _pressure_eta(last(spins), ctx, T)
    pmax > 0.0 && pmax > pmin || return nothing
    margin = 1.0e-10 * max(abs(pmax), abs(pmin), 1.0)
    lower = max(pmin + margin, pmax * 1.0e-14)
    upper = pmax - margin
    0.0 < lower < upper || return nothing

    function difference(logP)
        P = exp(logP)
        roots = _etas_at_pressure(ctx, T, P, spins)
        length(roots) >= 2 ||
            error("coexistence pressure does not have distinct vapor and liquid roots")
        return _gibbs_reduced(last(roots) / ctx.c3, ctx) -
               _gibbs_reduced(first(roots) / ctx.c3, ctx)
    end
    flo = difference(log(lower))
    fhi = difference(log(upper))
    _opposite(flo, fhi) || return nothing
    lp = _bisect(difference, log(lower), log(upper); rtol=1.0e-12)
    P = exp(lp)
    roots = _etas_at_pressure(ctx, T, P, spins)
    length(roots) >= 2 || return nothing
    rhoV = first(roots) / ctx.c3
    rhoL = last(roots) / ctx.c3
    rhoL > rhoV * (1.0 + 1.0e-5) || return nothing
    return (P=P, rhoL=rhoL, rhoV=rhoV)
end