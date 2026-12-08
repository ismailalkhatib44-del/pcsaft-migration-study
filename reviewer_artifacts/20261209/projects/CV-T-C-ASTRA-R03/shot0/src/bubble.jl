function failed_bubble(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

# Computing both fractions separately retains trace components at large logits.
function binary_composition(s)
    if s >= 0
        v = exp(-s)
        return [1 / (1 + v), v / (1 + v)]
    else
        v = exp(s)
        return [v / (1 + v), 1 / (1 + v)]
    end
end

function bubble_pair(T, P, y, liquid, liquid_knots, p)
    el = chosen_root(liquid, P, "liquid", liquid_knots)
    vapor = prepare(T, y, p)
    ev = chosen_root(vapor, P, "vapor")
    rl = el / liquid.ceta
    rv = ev / vapor.ceta
    rl > rv * (1 + 1e-5) ||
        throw(ErrorException("liquid and vapor roots have collapsed"))
    lp = fugacity(liquid, el)
    vp = fugacity(vapor, ev)
    return (el=el, ev=ev, rl=rl, rv=rv, lp=lp, vp=vp, vapor=vapor)
end

function bubble_residual(T, qlog, slog, liquid, liquid_knots, p)
    isfinite(qlog) && isfinite(slog) ||
        throw(ErrorException("nonfinite bubble iterate"))
    abs(slog) < 700 || throw(ErrorException("composition iterate outside numerical range"))
    P = exp(qlog)
    isfinite(P) && P > 0 || throw(ErrorException("pressure iterate outside numerical range"))
    y = binary_composition(slog)
    pair = bubble_pair(T, P, y, liquid, liquid_knots, p)
    f = [log(liquid.x[i]) + pair.lp[i] - log(y[i]) - pair.vp[i] for i in 1:2]
    all(isfinite, f) || throw(ErrorException("nonfinite fugacity residual"))
    return f, pair
end

function safe_bubble_residual(args...)
    try
        return bubble_residual(args...)
    catch err
        numerical_exception(err) || rethrow()
        return nothing
    end
end

maxnorm(v) = maximum(abs, v)

function bubble_result(T, qlog, slog, liquid, knots, p)
    f, pair = bubble_residual(T, qlog, slog, liquid, knots, p)
    P = exp(qlog)
    pl = pressure_eta(liquid, pair.el)
    pv = pressure_eta(pair.vapor, pair.ev)
    ok = maxnorm(f) < 2e-8 &&
         abs(pl - P) <= max(2e-5, 2e-8 * P) &&
         abs(pv - P) <= max(2e-5, 2e-8 * P)
    return (P_Pa=P, y_vapor=binary_composition(slog),
            rho_liquid_mol_m3=pair.rl, rho_vapor_mol_m3=pair.rv,
            converged=ok, fugacity_residual=maxnorm(f),
            message=ok ? "converged" : "final equilibrium closure check failed")
end

# Jacobian columns use central differences where both perturbed phase roots
# exist, and one-sided differences near a spinodal boundary.
function bubble_jacobian(T, qlog, slog, liquid, knots, p, f)
    J = zeros(2, 2)
    for col in 1:2
        found = false
        h = 2e-4
        for _ in 1:6
            dq = col == 1 ? h : 0.0
            ds = col == 2 ? h : 0.0
            plus = safe_bubble_residual(T, qlog + dq, slog + ds, liquid, knots, p)
            minus = safe_bubble_residual(T, qlog - dq, slog - ds, liquid, knots, p)
            if plus !== nothing && minus !== nothing
                J[:, col] = (plus[1] .- minus[1]) ./ (2 * h)
                found = true
            elseif plus !== nothing
                J[:, col] = (plus[1] .- f) ./ h
                found = true
            elseif minus !== nothing
                J[:, col] = (f .- minus[1]) ./ h
                found = true
            end
            found && break
            h /= 4
        end
        found || return nothing
    end
    return J
end

function bubble_newton(T, qlog, slog, liquid, knots, p)
    for _ in 1:65
        current = safe_bubble_residual(T, qlog, slog, liquid, knots, p)
        current === nothing && return nothing
        f, pair = current
        merit = maxnorm(f)
        if merit < 3e-9
            result = bubble_result(T, qlog, slog, liquid, knots, p)
            return result.converged ? result : nothing
        end
        J = bubble_jacobian(T, qlog, slog, liquid, knots, p, f)
        J === nothing && return nothing
        det = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
        isfinite(det) && abs(det) > 1e-14 || return nothing
        dq = (-f[1] * J[2, 2] + J[1, 2] * f[2]) / det
        ds = (J[2, 1] * f[1] - J[1, 1] * f[2]) / det
        isfinite(dq) && isfinite(ds) || return nothing
        scale = max(1.0, abs(dq) / 2, abs(ds) / 3)
        dq /= scale
        ds /= scale
        accepted = false
        alpha = 1.0
        for _ in 1:18
            trial = safe_bubble_residual(T, qlog + alpha * dq, slog + alpha * ds,
                                         liquid, knots, p)
            if trial !== nothing && maxnorm(trial[1]) < merit * (1 - 1e-4 * alpha)
                qlog += alpha * dq
                slog += alpha * ds
                accepted = true
                break
            end
            alpha /= 2
        end
        if !accepted
            # Damped successive substitution supplies a second search direction.
            weights = [log(liquid.x[i]) + pair.lp[i] - pair.vp[i] for i in 1:2]
            wmax = maximum(weights)
            logsum = wmax + log(sum(exp.(weights .- wmax)))
            target_s = weights[1] - weights[2]
            dq = clamp(logsum, -1.5, 1.5)
            ds = clamp(target_s - slog, -2.0, 2.0)
            alpha = 0.5
            for _ in 1:16
                trial = safe_bubble_residual(T, qlog + alpha * dq, slog + alpha * ds,
                                             liquid, knots, p)
                if trial !== nothing && maxnorm(trial[1]) < merit
                    qlog += alpha * dq
                    slog += alpha * ds
                    accepted = true
                    break
                end
                alpha /= 2
            end
        end
        accepted || return nothing
    end
    return nothing
end

# Endpoint compositions reduce to a pure-fluid saturation calculation.
function endpoint_bubble(T, liquid, knots, p)
    length(knots) >= 4 ||
        return failed_bubble("no distinct liquid and vapor branches found")
    extrema = [pressure_eta(liquid, e) for e in knots[2:end-1]]
    upper = maximum(extrema)
    lower = max(0.0, minimum(extrema))
    upper > lower && upper > 0 ||
        return failed_bubble("no positive coexistence pressure interval found")
    span = upper - lower
    pscale = R * T / liquid.ceta
    plo = max(lower + span * 1e-10, pscale * 1e-13)
    phi = upper - span * 1e-10
    phi > plo || return failed_bubble("coexistence interval is numerically unresolved")
    active = argmax(liquid.x)

    function residual(qlog)
        P = exp(qlog)
        roots = density_roots(liquid, P, knots)
        length(roots) >= 2 ||
            throw(ErrorException("two stable roots required for saturation"))
        ev, el = first(roots), last(roots)
        el > ev * (1 + 1e-5) ||
            throw(ErrorException("saturation roots have collapsed"))
        return fugacity(liquid, el)[active] - fugacity(liquid, ev)[active]
    end

    previous = nothing
    solution = nothing
    for qlog in range(log(plo), log(phi); length=181)
        value = try
            residual(qlog)
        catch err
            numerical_exception(err) || rethrow()
            previous = nothing
            continue
        end
        if abs(value) < 1e-10
            solution = qlog
            break
        end
        if previous !== nothing && signbit(value) != signbit(previous[2])
            solution = bisect(residual, previous[1], qlog)
            break
        end
        previous = (qlog, value)
    end
    solution === nothing &&
        return failed_bubble("could not bracket pure-fluid saturation")
    P = exp(solution)
    roots = density_roots(liquid, P, knots)
    ev, el = first(roots), last(roots)
    mismatch = abs(residual(solution))
    ok = mismatch < 2e-8 &&
         abs(pressure_eta(liquid, el) - P) <= max(2e-5, 2e-8 * P) &&
         abs(pressure_eta(liquid, ev) - P) <= max(2e-5, 2e-8 * P)
    return (P_Pa=P, y_vapor=copy(liquid.x),
            rho_liquid_mol_m3=el / liquid.ceta,
            rho_vapor_mol_m3=ev / liquid.ceta,
            converged=ok, fugacity_residual=mismatch,
            message=ok ? "converged" : "saturation closure check failed")
end

"""
    bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Find an isothermal binary incipient vapor by equating component fugacities.
Uses bounded Newton steps in log pressure and vapor-composition log odds,
multiple initial estimates, and explicit rejection of collapsed phase roots.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    T = positive_scalar(T_K, "temperature")
    xx, p = parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 || throw(ArgumentError("bubble_point requires two components"))
    masses(molar_mass_g_mol, 2)
    try
        liquid = prepare(T, xx, p)
        knots = landscape(liquid)
        any(iszero, xx) && return endpoint_bubble(T, liquid, knots, p)

        pscale = R * T / liquid.ceta
        # This estimate uses only supplied segment parameters; it is not a
        # compound-specific vapor-pressure correlation.
        logodds = log(xx[1]) - log(xx[2])
        volatility = 6 * (p.m[2] * p.energy[2] - p.m[1] * p.energy[1]) / T
        s_est = clamp(logodds + volatility, -30.0, 30.0)
        s_starts = unique([s_est, logodds, -2.5, 2.5, 0.0, -6.0, 6.0])

        minimum_liquid_pressure = length(knots) >= 4 ?
            max(0.0, pressure_eta(liquid, knots[end - 1])) : 0.0
        pressures = [max(pscale * f, minimum_liquid_pressure + pscale * 1e-5)
                     for f in (1e-4, 1e-3, 0.01, 0.05, 0.15)]
        # Try the strongest parameter-based estimate first at each pressure.
        for s0 in s_starts
            for P0 in unique(pressures)
                result = bubble_newton(T, log(P0), s0, liquid, knots, p)
                result === nothing || return result
            end
        end
        return failed_bubble("no separated binary bubble point converged; a bubble point may not exist at this temperature")
    catch err
        numerical_exception(err) || rethrow()
        return failed_bubble(sprint(showerror, err))
    end
end