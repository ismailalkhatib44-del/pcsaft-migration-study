# Resolve monotone mechanically stable intervals before solving P(rho)=Ptarget.
# A logarithmic dilute grid is followed by a uniform packing-fraction grid.
const ETA_GRID = (
    0.0,
    (10.0^(-12.0 + j / 8.0) for j in 0:80)...,
    (0.01 + (ETA_MAX - 0.01) * j / 512 for j in 1:512)...,
)

struct Isotherm{C}
    ctx::C
    intervals::Vector{NTuple{4,Float64}}
end

function _spinodal_root(ctx, lo, hi)
    flo = _slope(lo, ctx)
    fhi = _slope(hi, ctx)
    flo == 0 && return lo
    fhi == 0 && return hi
    for iteration in 1:80
        mid = (lo + hi) / 2
        (mid == lo || mid == hi) && return mid
        fm = _slope(mid, ctx)
        isfinite(fm) || return mid
        fm == 0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

# Refine sampled extrema to expose narrow near-critical loops that would
# otherwise lie entirely between two positive-slope grid samples.
function _slope_extremum(ctx, lo, hi, sense)
    golden = (sqrt(5.0) - 1) / 2
    a = hi - golden * (hi - lo)
    b = lo + golden * (hi - lo)
    fa = sense * _slope(a, ctx)
    fb = sense * _slope(b, ctx)
    for iteration in 1:44
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - golden * (hi - lo)
            fa = sense * _slope(a, ctx)
        else
            lo = a
            a = b
            fa = fb
            b = lo + golden * (hi - lo)
            fb = sense * _slope(b, ctx)
        end
    end
    return (lo + hi) / 2
end

function _isotherm(ctx)
    slopes = [_slope(e, ctx) for e in ETA_GRID]
    spinodals = Float64[]
    for i in 1:(length(ETA_GRID) - 1)
        fa, fb = slopes[i], slopes[i + 1]
        if isfinite(fa) && isfinite(fb)
            fa == 0 && push!(spinodals, ETA_GRID[i])
            if signbit(fa) != signbit(fb)
                push!(spinodals,
                      _spinodal_root(ctx, ETA_GRID[i], ETA_GRID[i + 1]))
            end
        end
    end

    for i in 2:(length(ETA_GRID) - 1)
        fa, fm, fb = slopes[i - 1], slopes[i], slopes[i + 1]
        all(isfinite, (fa, fm, fb)) || continue
        sense = if fa > 0 && fm > 0 && fb > 0 && fm < min(fa, fb)
            1.0
        elseif fa < 0 && fm < 0 && fb < 0 && fm > max(fa, fb)
            -1.0
        else
            0.0
        end
        sense == 0 && continue
        e = _slope_extremum(ctx, ETA_GRID[i - 1], ETA_GRID[i + 1], sense)
        fe = _slope(e, ctx)
        if isfinite(fe) && sense * fe < 0
            push!(spinodals, _spinodal_root(ctx, ETA_GRID[i - 1], e))
            push!(spinodals, _spinodal_root(ctx, e, ETA_GRID[i + 1]))
        end
    end

    sort!(spinodals)
    unique_spins = Float64[]
    for e in spinodals
        if 0 < e < ETA_MAX &&
           (isempty(unique_spins) || e - last(unique_spins) > 1.0e-11)
            push!(unique_spins, e)
        end
    end
    bounds = [0.0; unique_spins; ETA_MAX]
    intervals = NTuple{4,Float64}[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        _slope((lo + hi) / 2, ctx) > 0 || continue
        plo, phi = _pressure_eta(lo, ctx), _pressure_eta(hi, ctx)
        if isfinite(plo) && isfinite(phi) && phi > plo
            push!(intervals, (lo, hi, plo, phi))
        end
    end
    return Isotherm(ctx, intervals)
end

function _eta_root(P, ctx, interval)
    lo, hi, plo, phi = interval
    scale = R * ctx.T / ctx.factor
    ideal = P / scale
    eta = lo == 0 && 0 < ideal < hi ? ideal : (lo + hi) / 2
    best_eta = eta
    best_error = Inf
    for iteration in 1:110
        f = _pressure_eta(eta, ctx) - P
        if isfinite(f) && abs(f) < best_error
            best_error = abs(f)
            best_eta = eta
        end
        tolerance = max(5.0e-12 * P,
                        128 * eps(Float64) * scale * max(eta, 1.0e-300))
        abs(f) <= tolerance && return eta

        if !isfinite(f)
            eta = (lo + hi) / 2
            continue
        elseif f > 0
            hi = eta
        else
            lo = eta
        end
        derivative = scale * _slope(eta, ctx)
        candidate = eta - f / derivative
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = (lo + hi) / 2
        end
        (candidate == eta || candidate == lo || candidate == hi) && break
        eta = candidate
    end
    return best_eta
end

function _density_roots(P, iso::Isotherm)
    ctx = iso.ctx
    roots = Float64[]
    scale = R * ctx.T / ctx.factor
    for interval in iso.intervals
        lo, hi, plo, phi = interval
        plo <= P <= phi || continue
        eta = _eta_root(P, ctx, interval)
        s = _at_eta(eta, ctx)
        err = abs(_pressure_eta(eta, ctx) - P)
        tolerance = max(1.0e-9 * P,
                        256 * eps(Float64) * scale * max(eta, 1.0e-300))
        if isfinite(err) && err <= tolerance && s.Z > 0 &&
           _slope(eta, ctx) > 0
            if isempty(roots) || abs(eta - last(roots)) > 1.0e-11
                push!(roots, eta)
            end
        end
    end
    return roots
end