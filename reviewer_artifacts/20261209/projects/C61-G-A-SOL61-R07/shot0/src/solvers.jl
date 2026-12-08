# Locate pressure turning points before solving density. Roots on unstable
# intervals are excluded, and a failed iteration is never reported as valid.

function _bisect_zero(f, left, right)
    fl = f(left)
    fr = f(right)
    fl == 0 && return left
    fr == 0 && return right
    signbit(fl) != signbit(fr) ||
        throw(ArgumentError("internal root bracket does not change sign"))
    for iteration in 1:100
        middle = (left + right) / 2
        fm = f(middle)
        fm == 0 && return middle
        if signbit(fm) == signbit(fl)
            left = middle
            fl = fm
        else
            right = middle
        end
        right - left <= 8 * eps(Float64) *
                        max(abs(left), abs(right), 1e-12) && break
    end
    return (left + right) / 2
end

function _golden_minimum(f, left, right)
    ratio = (sqrt(5.0) - 1) / 2
    c = right - ratio * (right - left)
    d = left + ratio * (right - left)
    fc, fd = f(c), f(d)
    for iteration in 1:55
        if fc < fd
            right = d
            d, fd = c, fc
            c = right - ratio * (right - left)
            fc = f(c)
        else
            left = c
            c, fc = d, fd
            d = left + ratio * (right - left)
            fd = f(d)
        end
    end
    e = (left + right) / 2
    return e, f(e)
end

function _turning_points(pack)
    grid = vcat(
        0.0,
        exp.(range(log(1e-12), log(0.02); length = 100)),
        collect(range(0.02, ETA_MAX; length = 400))[2:end],
    )
    derivative = e -> _dpeta(pack, e)
    slopes = derivative.(grid)
    all(isfinite, slopes) ||
        throw(DomainError(pack.T, "nonfinite pressure derivative in density search"))
    points = Float64[]
    for j in 1:(length(grid) - 1)
        if slopes[j] == 0
            push!(points, grid[j])
        elseif signbit(slopes[j]) != signbit(slopes[j + 1])
            push!(points, _bisect_zero(derivative, grid[j], grid[j + 1]))
        end
    end

    # A narrow near-critical negative-slope interval can lie between grid
    # points. Refine sampled positive local minima to recover its boundaries.
    for j in 2:(length(grid) - 1)
        if slopes[j - 1] > 0 && slopes[j] > 0 && slopes[j + 1] > 0 &&
           slopes[j] < slopes[j - 1] && slopes[j] < slopes[j + 1]
            e, value = _golden_minimum(derivative, grid[j - 1], grid[j + 1])
            if value < 0
                push!(points, _bisect_zero(derivative, grid[j - 1], e))
                push!(points, _bisect_zero(derivative, e, grid[j + 1]))
            end
        end
    end

    sort!(points)
    distinct = Float64[]
    for e in points
        if 0 < e < ETA_MAX &&
           (isempty(distinct) || abs(e - last(distinct)) > 1e-12)
            push!(distinct, e)
        end
    end
    return distinct
end

function _root_context(pack)
    nodes = vcat(0.0, _turning_points(pack), ETA_MAX)
    pressures = [_pressure_eta(pack, e) for e in nodes]
    all(isfinite, pressures) ||
        throw(DomainError(pack.T, "nonfinite pressure in density search"))
    return (pack = pack, nodes = nodes, pressures = pressures)
end

function _pressure_root(pack, target, left, right)
    fl = _pressure_eta(pack, left) - target
    fr = _pressure_eta(pack, right) - target
    fl == 0 && return left
    fr == 0 && return right
    x = (left + right) / 2
    tolerance = max(1e-6, target * 1e-10)
    for iteration in 1:130
        f = _pressure_eta(pack, x) - target
        abs(f) <= tolerance && return x
        if signbit(f) == signbit(fl)
            left = x
            fl = f
        else
            right = x
            fr = f
        end
        dp = _dpeta(pack, x)
        trial = x - f / dp
        if !isfinite(trial) || !(left < trial < right)
            trial = (left + right) / 2
        end
        if trial == x
            break
        end
        x = trial
    end
    candidates = (left, x, right)
    errors = map(e -> abs(_pressure_eta(pack, e) - target), candidates)
    return candidates[argmin(errors)]
end

function _density_roots(context, P)
    roots = Float64[]
    pack = context.pack
    for j in 1:(length(context.nodes) - 1)
        left, right = context.nodes[j], context.nodes[j + 1]
        fl = context.pressures[j] - P
        fr = context.pressures[j + 1] - P
        if fl == 0 || fr == 0 || signbit(fl) != signbit(fr)
            e = _pressure_root(pack, P, left, right)
            if 0 < e < ETA_MAX &&
               _dpeta(pack, e) > 0 &&
               abs(_pressure_eta(pack, e) - P) <= max(1e-5, 1e-8 * P)
                push!(roots, e)
            end
        end
    end
    sort!(roots)
    distinct = Float64[]
    for e in roots
        if isempty(distinct) ||
           abs(e - last(distinct)) > 1e-10 * max(abs(e), 1e-10)
            push!(distinct, e)
        end
    end
    return distinct
end

function _phase_at(context, P, branch)
    roots = _density_roots(context, P)
    isempty(roots) && return nothing
    e = branch == "liquid" ? last(roots) : first(roots)
    return _at_eta(context.pack, e)
end

function _logistic(w)
    if w >= 0
        return 1 / (1 + exp(-w))
    else
        e = exp(w)
        return e / (1 + e)
    end
end

_softplus(w) = max(w, 0.0) + log1p(exp(-abs(w)))

function _logsum2(a, b)
    maximum = max(a, b)
    return maximum + log(exp(a - maximum) + exp(b - maximum))
end

function _bubble_eval(context, z)
    logP, w = z
    all(isfinite, z) && -700 < logP < 700 && abs(w) < 650 || return nothing
    P = exp(logP)
    y = [_logistic(w), _logistic(-w)]
    all(t -> isfinite(t) && t > 0, y) || return nothing
    L = _phase_at(context, P, "liquid")
    L === nothing && return nothing
    vapor_context = _root_context(
        _prepare(context.pack.T, y, context.pack.model)
    )
    V = _phase_at(vapor_context, P, "vapor")
    V === nothing && return nothing

    # Exclude the ever-present homogeneous/trivial solution.
    L.rho_mol_m3 > V.rho_mol_m3 * (1 + 1e-5) || return nothing
    logy1 = -_softplus(-w)
    logy2 = -_softplus(w)
    r = (
        log(context.pack.x[1]) + L.lnphi[1] - logy1 - V.lnphi[1],
        log(context.pack.x[2]) + L.lnphi[2] - logy2 - V.lnphi[2],
    )
    all(isfinite, r) || return nothing
    return (P = P, y = y, L = L, V = V, r = r)
end

_residual_norm(result) = max(abs(result.r[1]), abs(result.r[2]))

function _bubble_column(context, z, current, index)
    h = 1e-4
    zp = index == 1 ? (z[1] + h, z[2]) : (z[1], z[2] + h)
    zm = index == 1 ? (z[1] - h, z[2]) : (z[1], z[2] - h)
    plus = _bubble_eval(context, zp)
    minus = _bubble_eval(context, zm)
    if plus !== nothing && minus !== nothing
        return ((plus.r[1] - minus.r[1]) / (2 * h),
                (plus.r[2] - minus.r[2]) / (2 * h))
    elseif plus !== nothing
        return ((plus.r[1] - current.r[1]) / h,
                (plus.r[2] - current.r[2]) / h)
    elseif minus !== nothing
        return ((current.r[1] - minus.r[1]) / h,
                (current.r[2] - minus.r[2]) / h)
    end
    return nothing
end

function _bubble_line_search(context, z, step, oldnorm)
    all(isfinite, step) || return nothing
    scale = max(1.0, abs(step[1]), abs(step[2]) / 2.5)
    direction = (step[1] / scale, step[2] / scale)
    factor = 1.0
    for iteration in 1:18
        trial = (z[1] + factor * direction[1],
                 z[2] + factor * direction[2])
        result = _bubble_eval(context, trial)
        if result !== nothing
            value = _residual_norm(result)
            if value < oldnorm * (1 - 1e-4 * factor) || value < 2e-9
                return trial, result
            end
        end
        factor /= 2
    end
    return nothing
end

function _bubble_newton(context, initial)
    z = initial
    current = _bubble_eval(context, z)
    current === nothing && return nothing
    for iteration in 1:65
        value = _residual_norm(current)
        value < 2e-9 && return current
        column1 = _bubble_column(context, z, current, 1)
        column2 = _bubble_column(context, z, current, 2)
        accepted = nothing
        if column1 !== nothing && column2 !== nothing
            a, c = column1
            b, d = column2
            determinant = a * d - b * c
            if isfinite(determinant) && abs(determinant) > 1e-13
                r1, r2 = current.r
                step = (
                    -(d * r1 - b * r2) / determinant,
                    -(-c * r1 + a * r2) / determinant,
                )
                accepted = _bubble_line_search(context, z, step, value)
            end
        end

        if accepted === nothing
            # Fugacity-ratio substitution supplies a fallback direction.
            logq1 = -_softplus(-z[2]) + current.r[1]
            logq2 = -_softplus(z[2]) + current.r[2]
            step = (_logsum2(logq1, logq2), logq1 - logq2 - z[2])
            accepted = _bubble_line_search(context, z, step, value)
        end
        accepted === nothing && return nothing
        z, current = accepted
    end
    return _residual_norm(current) < 2e-9 ? current : nothing
end

function _pure_eval(context, P, active)
    roots = _density_roots(context, P)
    length(roots) >= 2 || return nothing
    L = _at_eta(context.pack, last(roots))
    V = _at_eta(context.pack, first(roots))
    (L === nothing || V === nothing) && return nothing
    L.rho_mol_m3 > V.rho_mol_m3 * (1 + 1e-5) || return nothing
    residual = L.lnphi[active] - V.lnphi[active]
    isfinite(residual) || return nothing
    return (P = P, y = copy(context.pack.x), L = L, V = V,
            r = (residual, residual))
end

function _pure_bubble(context, active)
    length(context.nodes) >= 4 || return nothing
    extrema = context.pressures[2:(end - 1)]
    scale = KB * context.pack.T * 1e30 / context.pack.c[4]
    high = maximum(extrema)
    high > 0 || return nothing
    low = max(scale * 1e-12, minimum(extrema))
    low += max(scale * 1e-14, high * 1e-10)
    high *= 1 - 1e-10
    0 < low < high || return nothing
    previous = nothing

    for logP in range(log(low), log(high); length = 180)
        current = _pure_eval(context, exp(logP), active)
        if current === nothing
            previous = nothing
            continue
        end
        f = current.r[1]
        abs(f) < 2e-9 && return current
        if previous !== nothing && signbit(f) != signbit(previous.f)
            left, right = previous.logP, logP
            fl = previous.f
            for iteration in 1:95
                middle = (left + right) / 2
                result = _pure_eval(context, exp(middle), active)
                result === nothing && break
                fm = result.r[1]
                abs(fm) < 2e-9 && return result
                if signbit(fm) == signbit(fl)
                    left = middle
                    fl = fm
                else
                    right = middle
                end
            end
        end
        previous = (logP = logP, f = f)
    end
    return nothing
end