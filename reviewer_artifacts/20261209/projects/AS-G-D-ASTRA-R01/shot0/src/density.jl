# The logarithmic part resolves dilute states. Linear samples locate
# extrema in dense fluids. Local minimization also checks for a narrow
# negative-slope interval hidden between positive sampled slopes.
const ETA_GRID = sort!(unique!(vcat(
    [0.0],
    exp.(range(log(1.0e-12), log(0.02); length=64)),
    collect(range(0.0, ETA_MAX; length=641))
)))

function _bisect_zero(f, lo, hi, flo, fhi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) || return nothing
    for _ in 1:100
        mid = lo + 0.5 * (hi - lo)
        fm = f(mid)
        isfinite(fm) || return nothing
        if fm == 0.0 || hi - lo <= 2.0e-14 * max(abs(mid), 1.0e-4)
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    lo + 0.5 * (hi - lo)
end

function _golden_minimum(f, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa, fb = f(a), f(b)
    for _ in 1:60
        if fa < fb
            hi, b, fb = b, a, fa
            a = hi - ratio * (hi - lo)
            fa = f(a)
        else
            lo, a, fa = a, b, fb
            b = lo + ratio * (hi - lo)
            fb = f(b)
        end
    end
    fa < fb ? (a, fa) : (b, fb)
end

function _isotherm(ctx)
    slope = eta -> _pressure_slope(ctx, eta)
    ds = [slope(e) for e in ETA_GRID]
    all(isfinite, ds) || return nothing
    turns = Float64[]

    for i in 1:(length(ETA_GRID) - 1)
        lo, hi = ETA_GRID[i], ETA_GRID[i + 1]
        dl, dh = ds[i], ds[i + 1]
        if dl == 0.0 && lo > 0.0
            push!(turns, lo)
        elseif signbit(dl) != signbit(dh)
            root = _bisect_zero(slope, lo, hi, dl, dh)
            root === nothing || push!(turns, root)
        end
    end

    for i in 2:(length(ETA_GRID) - 1)
        lo, hi = ETA_GRID[i - 1], ETA_GRID[i + 1]
        if ds[i] >= 0.0 && ds[i] < ds[i - 1] && ds[i] < ds[i + 1]
            em, dm = _golden_minimum(slope, lo, hi)
            if isfinite(dm) && dm < 0.0
                r1 = _bisect_zero(slope, lo, em, ds[i - 1], dm)
                r2 = _bisect_zero(slope, em, hi, dm, ds[i + 1])
                r1 === nothing || push!(turns, r1)
                r2 === nothing || push!(turns, r2)
            end
        elseif ds[i] <= 0.0 && ds[i] > ds[i - 1] && ds[i] > ds[i + 1]
            em, negdm = _golden_minimum(e -> -slope(e), lo, hi)
            dm = -negdm
            if isfinite(dm) && dm > 0.0
                r1 = _bisect_zero(slope, lo, em, ds[i - 1], dm)
                r2 = _bisect_zero(slope, em, hi, dm, ds[i + 1])
                r1 === nothing || push!(turns, r1)
                r2 === nothing || push!(turns, r2)
            end
        end
    end

    sort!(turns)
    bounds = [0.0]
    for e in turns
        if 0.0 < e < ETA_MAX &&
           e - bounds[end] > 2.0e-12 * max(abs(e), 1.0e-4)
            push!(bounds, e)
        end
    end
    push!(bounds, ETA_MAX)
    pressures = [first(_eos_eta(ctx, e)) for e in bounds]
    all(isfinite, pressures) || return nothing
    (ctx=ctx, bounds=bounds, pressures=pressures)
end

# Absolute roundoff allowance is capped by a relative allowance at
# small pressures, so a tiny target cannot accept an arbitrary zero.
_pressure_tolerance(P) = max(2.0e-10 * P, min(2.0e-7, 1.0e-7 * P))

function _solve_density(ctx, P, lo, hi)
    plo = first(_eos_eta(ctx, lo))
    phi = first(_eos_eta(ctx, hi))
    plo <= P <= phi || return nothing

    ideal_eta = P * NUMBER_DENSITY_FACTOR * ctx.c[4] / (R * ctx.T)
    eta = lo < ideal_eta < hi ? ideal_eta : lo + 0.5 * (hi - lo)
    tolerance = _pressure_tolerance(P)

    for _ in 1:140
        pj, zj = _eos_eta(ctx, _seed(eta, Val(1), 1))
        p, derivative, z = pj.v, pj.d[1], zj.v
        isfinite(p) && isfinite(derivative) && isfinite(z) || return nothing
        f = p - P
        if abs(f) <= tolerance && eta > 0.0 && z > 0.0 && derivative > 0.0
            return eta
        end

        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        candidate = derivative > 0.0 ? eta - f / derivative : NaN
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = lo + 0.5 * (hi - lo)
        end
        if candidate == eta
            candidate = lo + 0.5 * (hi - lo)
            candidate == eta && return nothing
        end
        eta = candidate
    end
    nothing
end

function _density_roots(iso, P)
    roots = Tuple{Float64,Int}[]
    for i in 1:(length(iso.bounds) - 1)
        lo, hi = iso.bounds[i], iso.bounds[i + 1]
        plo, phi = iso.pressures[i], iso.pressures[i + 1]
        # Only mechanically stable, increasing-pressure intervals.
        if phi > plo && plo <= P <= phi &&
           _pressure_slope(iso.ctx, lo + 0.5 * (hi - lo)) > 0.0
            e = _solve_density(iso.ctx, P, lo, hi)
            if e !== nothing
                if isempty(roots) ||
                   abs(e - roots[end][1]) > 1.0e-10 * max(e, 1.0e-8)
                    push!(roots, (e, i))
                end
            end
        end
    end
    sort!(roots; by=first)
    roots
end

function _phase_eta(iso, P, phase; strict=false)
    roots = _density_roots(iso, P)
    isempty(roots) && return nothing
    if phase === :vapor
        if strict
            for r in roots
                r[2] == 1 && return r[1]
            end
            return nothing
        end
        return roots[1][1]
    elseif phase === :liquid
        if strict
            branch = length(iso.bounds) - 1
            for r in reverse(roots)
                r[2] == branch && return r[1]
            end
            return nothing
        end
        return roots[end][1]
    end

    best_eta = nothing
    best_g = Inf
    for (eta, _) in roots
        g = _gibbs_reduced(iso.ctx, eta)
        if isfinite(g) && g < best_g
            best_g = g
            best_eta = eta
        end
    end
    best_eta
end