function _bisect(f, left, right; iterations=150)
    a, b = Float64(left), Float64(right)
    fa, fb = f(a), f(b)
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("root is not bracketed"))
    for _ in 1:iterations
        c = a + 0.5 * (b - a)
        (c == a || c == b) && return c
        fc = f(c)
        fc == 0.0 && return c
        if signbit(fc) == signbit(fa)
            a, fa = c, fc
        else
            b, fb = c, fc
        end
        b - a <= 2.0e-14 * max(abs(a), abs(b), 1.0e-30) && break
    end
    return a + 0.5 * (b - a)
end

function _golden_minimum(f, a, b)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc, fd = f(c), f(d)
    for _ in 1:55
        if fc < fd
            b, d, fd = d, c, fc
            c = b - ratio * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + ratio * (b - a)
            fd = f(d)
        end
    end
    return fc < fd ? c : d
end

# Locate stationary pressures before pressure inversion. This separates
# monotonically increasing branches and excludes unstable roots explicitly.
function _spinodals(t, q, p)
    grid = sort!(unique!(vcat(
        [0.0],
        exp.(range(log(1.0e-14), log(0.02); length=100)),
        collect(range(0.0, ETA_MAX; length=901)),
    )))
    derivative(e) = _properties(q, t, e, p).dp
    values = [derivative(e) for e in grid]
    extra = Float64[]

    # Resolve a narrow negative derivative well near a critical point even
    # when both grid endpoints have positive slopes.
    for i in 2:(length(grid) - 1)
        vl, vc, vr = values[i - 1], values[i], values[i + 1]
        if all(isfinite, (vl, vc, vr))
            if min(vl, vc, vr) > 0.0 && vc < vl && vc < vr
                e = _golden_minimum(derivative, grid[i - 1], grid[i + 1])
                derivative(e) < 0.0 && push!(extra, e)
            elseif max(vl, vc, vr) < 0.0 && vc > vl && vc > vr
                e = _golden_minimum(z -> -derivative(z), grid[i - 1], grid[i + 1])
                derivative(e) > 0.0 && push!(extra, e)
            end
        end
    end
    if !isempty(extra)
        grid = sort!(unique!(vcat(grid, extra)))
        values = [derivative(e) for e in grid]
    end

    roots = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        fa, fb = values[i], values[i + 1]
        all(isfinite, (fa, fb)) || continue
        if fa == 0.0
            push!(roots, a)
        elseif signbit(fa) != signbit(fb)
            push!(roots, _bisect(derivative, a, b))
        end
    end
    sort!(roots)
    result = Float64[]
    for e in roots
        if 0.0 < e < ETA_MAX &&
           (isempty(result) || abs(e - result[end]) > 1.0e-11 * max(e, 1.0e-8))
            push!(result, e)
        end
    end
    return result
end

function _pressure_root(t, pressure, q, p, left, right)
    a, b = left, right
    fa = _properties(q, t, a, p).P - pressure
    fb = _properties(q, t, b, p).P - pressure
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) == signbit(fb) && return nothing
    e = a + (b - a) * abs(fa) / (abs(fa) + abs(fb))
    for _ in 1:160
        v = _properties(q, t, e, p)
        f = v.P - pressure
        if abs(f) <= 2.0e-12 * pressure
            return e
        end
        if signbit(f) == signbit(fa)
            a, fa = e, f
        else
            b, fb = e, f
        end
        if b - a <= 3.0e-14 * max(abs(e), 1.0e-30)
            return a + 0.5 * (b - a)
        end
        trial = e - f / v.dp
        if !isfinite(trial) || !(a < trial < b)
            trial = a + 0.5 * (b - a)
        end
        (trial == a || trial == b || trial == e) &&
            (trial = a + 0.5 * (b - a))
        e = trial
    end
    return a + 0.5 * (b - a)
end

function _density_roots(t, pressure, q, p; spins=nothing)
    stationary = spins === nothing ? _spinodals(t, q, p) : spins
    boundaries = vcat([0.0], stationary, [ETA_MAX])
    roots = Float64[]
    scale = R * t / (NUMBER_DENSITY_FACTOR * q.c3)
    for i in 1:(length(boundaries) - 1)
        e = _pressure_root(t, pressure, q, p, boundaries[i], boundaries[i + 1])
        e === nothing && continue
        v = _properties(q, t, e, p)
        if e > 0.0 && v.dp > 0.0 && isfinite(v.P) &&
           abs(v.P - pressure) <= max(2.0e-8 * pressure, 2.0e-12 * scale)
            if isempty(roots) || abs(e - roots[end]) > 1.0e-10 * max(e, 1.0e-15)
                push!(roots, e)
            end
        end
    end
    return sort!(roots)
end

# Use the prescribed pressure in log(Z) when comparing Gibbs energies.
# This avoids amplified roundoff in an extremely low-pressure liquid root.
function _g_target(t, pressure, q, e, p)
    v = _properties(q, t, e, p)
    z = pressure / (R * t * v.rho)
    return v.a + (z - 1.0) - log(z)
end

function _pure_saturation(t, p)
    q = _prepare(t, [1.0], p)
    spins = _spinodals(t, q, p)
    length(spins) >= 2 || return nothing
    pmax = _properties(q, t, first(spins), p).P
    pmin = _properties(q, t, last(spins), p).P
    (isfinite(pmax) && isfinite(pmin) && pmax > max(0.0, pmin)) ||
        return nothing
    width = pmax - pmin
    plo = pmin > 0.0 ? pmin + 1.0e-9 * width : pmax * 1.0e-24
    phi = pmax - 1.0e-9 * min(width, pmax)
    (0.0 < plo < phi) || return nothing

    function trial(logp)
        pressure = exp(logp)
        roots = _density_roots(t, pressure, q, p; spins=spins)
        length(roots) >= 2 || return nothing
        ev, el = first(roots), last(roots)
        f = _g_target(t, pressure, q, el, p) -
            _g_target(t, pressure, q, ev, p)
        return (f=f, pressure=pressure, ev=ev, el=el)
    end

    # Scan for a sign bracket as some unusual parameter sets have extra loops.
    left = nothing
    right = nothing
    previous = nothing
    for lp in range(log(plo), log(phi); length=90)
        v = trial(lp)
        v === nothing && continue
        if previous !== nothing && signbit(v.f) != signbit(previous.f)
            left, right = previous, v
            break
        end
        previous = v
    end
    (left === nothing || right === nothing) && return nothing
    best = abs(left.f) < abs(right.f) ? left : right
    for _ in 1:100
        lp = 0.5 * (log(left.pressure) + log(right.pressure))
        v = trial(lp)
        v === nothing && return nothing
        abs(v.f) < abs(best.f) && (best = v)
        if abs(v.f) < 2.0e-11
            best = v
            break
        end
        if signbit(v.f) == signbit(left.f)
            left = v
        else
            right = v
        end
        abs(log(right.pressure / left.pressure)) < 2.0e-12 && break
    end
    rhol = best.el / (NUMBER_DENSITY_FACTOR * q.c3)
    rhov = best.ev / (NUMBER_DENSITY_FACTOR * q.c3)
    (abs(best.f) < 2.0e-7 && rhol > 1.001 * rhov) || return nothing
    return (P=best.pressure, rhol=rhol, rhov=rhov, error=abs(best.f))
end

_softplus(x) = max(x, 0.0) + log1p(exp(-abs(x)))

function _logsum2(a, b)
    c = max(a, b)
    return c + log(exp(a - c) + exp(b - c))
end

# Equal pressure and equal chemical potentials, formulated at fixed densities.
# These residuals do not require log(P), so Newton trials can cross a region
# of negative liquid pressure without invoking an invalid fugacity.
function _bubble_eval(t, x, p, u)
    all(isfinite, u) || return nothing
    rhol, rhov = exp(u[1]), exp(u[2])
    (isfinite(rhol) && isfinite(rhov) && rhol > 0.0 && rhov > 0.0) ||
        return nothing
    rhol > 1.0005 * rhov || return nothing
    logy = [-_softplus(-u[3]), -_softplus(u[3])]
    y = exp.(logy)
    all(z -> z > 0.0, y) || return nothing
    ql = _prepare(t, x, p)
    qv = _prepare(t, y, p)
    el = rhol * NUMBER_DENSITY_FACTOR * ql.c3
    ev = rhov * NUMBER_DENSITY_FACTOR * qv.c3
    (0.0 < el < ETA_MAX && 0.0 < ev < ETA_MAX) || return nothing
    vl = _properties(ql, t, el, p)
    vv = _properties(qv, t, ev, p)
    mul = _chemical(t, rhol, x, p, ql, vl)
    muv = _chemical(t, rhov, y, p, qv, vv)
    f = [
        (vl.P - vv.P) / (R * t * rhov),
        u[1] - u[2] + log(x[1]) - logy[1] + mul[1] - muv[1],
        u[1] - u[2] + log(x[2]) - logy[2] + mul[2] - muv[2],
    ]
    all(isfinite, f) || return nothing
    return (f=f, rhol=rhol, rhov=rhov, y=y,
            P=0.5 * (vl.P + vv.P), Pl=vl.P, Pv=vv.P,
            dpl=vl.dp, dpv=vv.dp, el=el, ev=ev)
end

function _bubble_acceptable(v)
    v === nothing && return false
    return maximum(abs.(v.f)) < 2.0e-9 &&
           v.Pl > 0.0 && v.Pv > 0.0 &&
           abs(v.Pl - v.Pv) <= 2.0e-8 * max(v.Pl, v.Pv) &&
           v.dpl > 0.0 && v.dpv > 0.0 &&
           v.rhol > 1.001 * v.rhov
end

function _bubble_newton(t, x, p, initial)
    u = Float64.(initial)
    current = _bubble_eval(t, x, p, u)
    current === nothing && return nothing
    for _ in 1:100
        _bubble_acceptable(current) && return current
        j = zeros(3, 3)
        h = 1.0e-5
        for k in 1:3
            up, um = copy(u), copy(u)
            up[k] += h
            um[k] -= h
            vp = _bubble_eval(t, x, p, up)
            vm = _bubble_eval(t, x, p, um)
            if vp !== nothing && vm !== nothing
                j[:, k] = (vp.f - vm.f) / (2.0 * h)
            elseif vp !== nothing
                j[:, k] = (vp.f - current.f) / h
            elseif vm !== nothing
                j[:, k] = (current.f - vm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, j) || return nothing
        oldmerit = sum(abs2, current.f)
        accepted = false
        for damping in (0.0, 1.0e-6, 1.0e-3, 0.1, 10.0)
            step = try
                damping == 0.0 ? -(j \ current.f) :
                    -((transpose(j) * j + damping * I) \
                      (transpose(j) * current.f))
            catch
                continue
            end
            all(isfinite, step) || continue
            factor = max(1.0, abs(step[1]) / 0.7,
                         abs(step[2]) / 0.9, abs(step[3]) / 3.0)
            step ./= factor
            for ls in 0:17
                alpha = 0.5^ls
                unew = u + alpha * step
                candidate = _bubble_eval(t, x, p, unew)
                candidate === nothing && continue
                merit = sum(abs2, candidate.f)
                if merit < oldmerit * (1.0 - 1.0e-4 * alpha) ||
                   _bubble_acceptable(candidate)
                    u, current = unew, candidate
                    accepted = true
                    break
                end
            end
            accepted && break
        end
        accepted || return nothing
    end
    return _bubble_acceptable(current) ? current : nothing
end

function _predict_bubble(t, x, p, previous)
    ql = _prepare(t, x, p)
    qv = _prepare(t, previous.y, p)
    el = previous.rhol * NUMBER_DENSITY_FACTOR * ql.c3
    ev = previous.rhov * NUMBER_DENSITY_FACTOR * qv.c3
    (0.0 < el < ETA_MAX && 0.0 < ev < ETA_MAX) || return nothing
    vl = _properties(ql, t, el, p)
    vv = _properties(qv, t, ev, p)
    mul = _chemical(t, previous.rhol, x, p, ql, vl)
    muv = _chemical(t, previous.rhov, previous.y, p, qv, vv)
    weights = log.(x) .+ mul .- muv
    total = _logsum2(weights[1], weights[2])
    logrhov = min(log(previous.rhol) + total,
                  log(previous.rhol / 1.01))
    return [log(previous.rhol), logrhov, weights[1] - weights[2]]
end

function _bubble_result(v)
    return (
        P_Pa=v.P,
        y_vapor=v.y ./ sum(v.y),
        rho_liquid_mol_m3=v.rhol,
        rho_vapor_mol_m3=v.rhov,
        fugacity_residual=maximum(abs.(v.f[2:3])),
        relative_pressure_residual=abs(v.Pl - v.Pv) / v.P,
        converged=true,
    )
end

function _bubble_failure(message)
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message=message,
    )
end