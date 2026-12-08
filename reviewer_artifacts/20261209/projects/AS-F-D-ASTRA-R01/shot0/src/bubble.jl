function _failed_bubble(n, message)
    return (
        P_Pa = NaN,
        y_vapor = fill(NaN, n),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false,
        max_log_fugacity_residual = NaN,
        message = message
    )
end

function _saturation_value(ctx, vaporbranch, liquidbranch, logP)
    P = exp(logP)
    etav = _invert_branch(ctx, P, vaporbranch)
    etal = _invert_branch(ctx, P, liquidbranch)
    (etav === nothing || etal === nothing) && return nothing
    etal > etav && etav > 0.0 || return nothing
    ql = _helmholtz(ctx.T, etal / ctx.c3, ctx.x, ctx.parameters)
    qv = _helmholtz(ctx.T, etav / ctx.c3, ctx.x, ctx.parameters)
    if !all(isfinite, (ql.a, ql.Z, qv.a, qv.Z)) ||
       ql.Z <= 0.0 || qv.Z <= 0.0
        return nothing
    end
    gap = _gibbs_reduced(ql) - _gibbs_reduced(qv)
    return (
        logP = logP,
        P_Pa = P,
        gap = gap,
        eta_liquid = etal,
        eta_vapor = etav,
        rho_liquid_mol_m3 = etal / (ctx.c3 * NUMBER_DENSITY_FACTOR),
        rho_vapor_mol_m3 = etav / (ctx.c3 * NUMBER_DENSITY_FACTOR)
    )
end

function _saturation_valid(ctx, point)
    point === nothing && return false
    abs(point.gap) <= 2.0e-8 || return false
    log(point.eta_liquid / point.eta_vapor) > 1.0e-5 || return false
    _pressure_slope(ctx, point.eta_liquid) > 0.0 || return false
    _pressure_slope(ctx, point.eta_vapor) > 0.0 || return false
    pl = _pressure_eta(ctx, point.eta_liquid)
    pv = _pressure_eta(ctx, point.eta_vapor)
    return abs(pl / point.P_Pa - 1.0) < 2.0e-7 &&
           abs(pv / point.P_Pa - 1.0) < 2.0e-7
end

function _pure_saturation(T, p)
    ctx = _density_context(T, [1.0], p)
    branches = _stable_branches(ctx)
    length(branches) >= 2 || return nothing
    vaporbranch = first(branches)
    liquidbranch = last(branches)
    pmin = max(0.0, vaporbranch[3], liquidbranch[3])
    pmax = min(vaporbranch[4], liquidbranch[4])
    pmax > pmin && pmax > 0.0 || return nothing
    width = pmax - pmin
    lower = pmin > 0.0 ? pmin + 1.0e-8 * width : pmax * 1.0e-12
    upper = pmax - 1.0e-8 * width
    0.0 < lower < upper || return nothing

    previous = nothing
    for z in range(log(lower), log(upper); length=88)
        point = _saturation_value(ctx, vaporbranch, liquidbranch, z)
        point === nothing && continue
        if _saturation_valid(ctx, point)
            return point
        end
        if previous !== nothing &&
           signbit(previous.gap) != signbit(point.gap)
            left = previous.logP
            right = point.logP
            fl = previous.gap
            for iteration in 1:90
                mid = left + 0.5 * (right - left)
                current = _saturation_value(ctx, vaporbranch, liquidbranch, mid)
                current === nothing && return nothing
                if _saturation_valid(ctx, current)
                    return current
                end
                if signbit(current.gap) == signbit(fl)
                    left = mid
                    fl = current.gap
                else
                    right = mid
                end
                right - left <= 2.0e-13 && break
            end
            return nothing
        end
        previous = point
    end
    return nothing
end

# Construct both fractions explicitly; 1-y loses trace fractions near y=1.
function _logistic_pair(w)
    if w >= 0.0
        t = exp(-w)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(w)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

# Unknowns are log(eta_liquid), log(eta_vapor), log(y1/y2).
# Compositions in this solver have two strictly positive entries.
function _bubble_value(u, liquidctx)
    all(isfinite, u) || return nothing
    loglimit = log(ETA_LIMIT)
    -690.0 < u[1] < loglimit || return nothing
    -690.0 < u[2] < loglimit || return nothing
    abs(u[3]) < 690.0 || return nothing

    T = liquidctx.T
    x = liquidctx.x
    p = liquidctx.parameters
    etal = exp(u[1])
    etav = exp(u[2])
    y = _logistic_pair(u[3])
    c3v = _moments(T, y, p).c3
    rhol = etal / (liquidctx.c3 * NUMBER_DENSITY_FACTOR)
    rhov = etav / (c3v * NUMBER_DENSITY_FACTOR)
    ql = _helmholtz(T, rhol * NUMBER_DENSITY_FACTOR, x, p)
    qv = _helmholtz(T, rhov * NUMBER_DENSITY_FACTOR, y, p)
    if !all(isfinite, (ql.a, ql.Z, qv.a, qv.Z)) ||
       ql.Z <= 0.0 || qv.Z <= 0.0
        return nothing
    end
    pl = R * T * rhol * ql.Z
    pv = R * T * rhov * qv.Z
    isfinite(pl) && isfinite(pv) && pl > 0.0 && pv > 0.0 ||
        return nothing
    phil = _lnphi(T, rhol, x, p, ql)
    phiv = _lnphi(T, rhov, y, p, qv)
    all(isfinite, phil) && all(isfinite, phiv) || return nothing
    residual = [
        log(pl) - log(pv),
        log(x[1]) + phil[1] - log(y[1]) - phiv[1],
        log(x[2]) + phil[2] - log(y[2]) - phiv[2]
    ]
    all(isfinite, residual) || return nothing
    return (
        F = residual,
        P_liquid = pl,
        P_vapor = pv,
        y = y,
        rho_liquid = rhol,
        rho_vapor = rhov,
        eta_liquid = etal,
        eta_vapor = etav
    )
end

function _bubble_jacobian(u, value, ctx)
    J = zeros(3, 3)
    for j in 1:3
        h = 1.0e-5 * max(1.0, abs(u[j]))
        found = false
        fallback = nothing
        for attempt in 1:22
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            plus = _bubble_value(up, ctx)
            minus = _bubble_value(um, ctx)
            if plus !== nothing && minus !== nothing
                J[:, j] = (plus.F - minus.F) / (2.0 * h)
                found = true
                break
            elseif plus !== nothing
                fallback = (plus.F - value.F) / h
            elseif minus !== nothing
                fallback = (value.F - minus.F) / h
            end
            h *= 0.5
        end
        if !found
            fallback === nothing && return nothing
            J[:, j] = fallback
        end
    end
    return all(isfinite, J) ? J : nothing
end

function _accept_bubble(value, liquidctx, liquidbranches)
    _maxabs(value.F) <= 3.0e-8 || return false
    separation = max(
        abs(log(value.rho_liquid / value.rho_vapor)),
        _maxabs(value.y - liquidctx.x)
    )
    separation > 1.0e-5 || return false

    vaporctx = _density_context(liquidctx.T, value.y, liquidctx.parameters)
    _pressure_slope(liquidctx, value.eta_liquid) > 0.0 || return false
    _pressure_slope(vaporctx, value.eta_vapor) > 0.0 || return false

    P = 0.5 * (value.P_liquid + value.P_vapor)
    lr = _density_roots(liquidctx, P, liquidbranches)
    vr = _density_roots(vaporctx, P, _stable_branches(vaporctx))
    isempty(lr) && return false
    isempty(vr) && return false
    # Select phase branches at each phase's own composition. No ordering
    # between the two molar densities is imposed for asymmetric mixtures.
    return abs(log(value.eta_liquid / last(lr))) < 5.0e-5 &&
           abs(log(value.eta_vapor / first(vr))) < 5.0e-5
end

function _newton_bubble(initial, liquidctx, liquidbranches)
    u = copy(initial)
    for iteration in 1:75
        value = _bubble_value(u, liquidctx)
        value === nothing && return nothing
        error = _maxabs(value.F)
        if error <= 3.0e-8
            return _accept_bubble(value, liquidctx, liquidbranches) ? value : nothing
        end
        J = _bubble_jacobian(u, value, liquidctx)
        J === nothing && return nothing
        scales = [max(norm(view(J, :, j)), 1.0) for j in 1:3]
        K = J ./ reshape(scales, 1, 3)
        accepted = false

        for damping in (0.0, 1.0e-6, 1.0e-3, 0.1, 10.0)
            scaledstep = try
                if damping == 0.0
                    -(K \ value.F)
                else
                    -((transpose(K) * K + damping * I) \
                      (transpose(K) * value.F))
                end
            catch err
                if err isa SingularException || err isa PosDefException
                    continue
                end
                rethrow()
            end
            all(isfinite, scaledstep) || continue
            step = scaledstep ./ scales
            limiter = max(1.0, abs(step[1]) / 0.4,
                          abs(step[2]) / 1.2, abs(step[3]) / 3.0)
            step ./= limiter
            alpha = 1.0
            for attempt in 1:30
                trial = u + alpha * step
                candidate = _bubble_value(trial, liquidctx)
                if candidate !== nothing
                    newerror = _maxabs(candidate.F)
                    if newerror < error * (1.0 - 1.0e-4 * alpha) ||
                       newerror < 2.0e-8
                        u = trial
                        accepted = true
                        break
                    end
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_output(value)
    return (
        P_Pa = 0.5 * (value.P_liquid + value.P_vapor),
        y_vapor = value.y ./ sum(value.y),
        rho_liquid_mol_m3 = value.rho_liquid,
        rho_vapor_mol_m3 = value.rho_vapor,
        converged = true,
        max_log_fugacity_residual = max(abs(value.F[2]), abs(value.F[3])),
        message = "Converged distinct phases with pressure and fugacity closure."
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble calculation. Pure endpoints, and a one-component
input as an extension, are handled by a pure-fluid saturation calculation.
A failed search returns `converged=false`; no critical or supercritical
coexistence result is fabricated.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    x = _composition(x_liquid, n)
    _masses(molar_mass_g_mol, n)

    active = findall(v -> v > 0.0, x)
    if length(active) == 1
        i = first(active)
        saturation = _pure_saturation(T, _component(p, i))
        saturation === nothing &&
            return _failed_bubble(n, "No converged pure-fluid saturation state.")
        return (
            P_Pa = saturation.P_Pa,
            y_vapor = copy(x),
            rho_liquid_mol_m3 = saturation.rho_liquid_mol_m3,
            rho_vapor_mol_m3 = saturation.rho_vapor_mol_m3,
            converged = true,
            max_log_fugacity_residual = abs(saturation.gap),
            message = "Converged pure-fluid saturation endpoint."
        )
    end

    liquidctx = _density_context(T, x, p)
    liquidbranches = _stable_branches(liquidctx)
    isempty(liquidbranches) &&
        return _failed_bubble(n, "No mechanically stable liquid branch found.")
    liquidbranch = last(liquidbranches)

    # Pure-fluid saturation estimates are only initial guesses.
    # When unavailable, use a dimensional EOS pressure scale.
    estimates = zeros(2)
    characteristic = liquidctx.pscale
    for i in 1:2
        pp = _component(p, i)
        cp = _density_context(T, [1.0], pp)
        characteristic = max(characteristic, cp.pscale)
        saturation = _pure_saturation(T, pp)
        estimates[i] = saturation === nothing ?
                       0.03 * cp.pscale : saturation.P_Pa
    end
    guessP = sum(x .* estimates)
    guessy = (x .* estimates) ./ guessP

    compositions = Vector{Vector{Float64}}()
    push!(compositions, guessy)
    push!(compositions, copy(x))
    for y1 in (0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99,
               1.0e-5, 1.0 - 1.0e-5, 1.0e-9, 1.0 - 1.0e-9)
        y = [y1, 1.0 - y1]
        if all(v -> _maxabs(v - y) > 1.0e-11, compositions)
            push!(compositions, y)
        end
    end

    pressures = Float64[]
    for factor in (1.0, 0.3, 3.0, 0.1, 10.0, 0.03, 30.0, 0.01, 100.0)
        push!(pressures, guessP * factor)
    end
    minimumP = max(0.0, liquidbranch[3])
    maximumP = liquidbranch[4]
    low = minimumP > 0.0 ?
          minimumP * (1.0 + 1.0e-7) :
          max(floatmin(Float64), min(guessP * 1.0e-6, characteristic * 1.0e-10))
    high = min(maximumP * (1.0 - 1.0e-8),
               max(2.0 * characteristic, 100.0 * guessP, 2.0 * minimumP))
    if 0.0 < low < high
        append!(pressures, exp.(range(log(low), log(high); length=18)))
    end
    filter!(P -> isfinite(P) && P > 0.0 &&
                 minimumP < P < maximumP, pressures)
    unique!(pressures)

    liquidseeds = Tuple{Float64,Float64}[]
    for P in pressures
        eta = _invert_branch(liquidctx, P, liquidbranch)
        if eta !== nothing && 0.0 < eta < ETA_LIMIT
            push!(liquidseeds, (P, eta))
        end
    end

    for y in compositions
        all(v -> v > 0.0, y) || continue
        vaporctx = _density_context(T, y, p)
        vaporbranches = _stable_branches(vaporctx)
        isempty(vaporbranches) && continue
        vaporbranch = first(vaporbranches)
        for (P, etal) in liquidseeds
            etav = _invert_branch(vaporctx, P, vaporbranch)
            etav === nothing && continue
            0.0 < etav < ETA_LIMIT || continue
            initial = [log(etal), log(etav), log(y[1]) - log(y[2])]
            result = _newton_bubble(initial, liquidctx, liquidbranches)
            result === nothing || return _bubble_output(result)
        end
    end

    return _failed_bubble(
        n,
        "Bubble search did not establish distinct stable phase roots with equilibrium closure."
    )
end