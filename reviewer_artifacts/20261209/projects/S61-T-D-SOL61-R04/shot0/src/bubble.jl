function _bubble_failure(x, message; residual=Inf, iterations=0)
    return (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        fugacity_log_residual=residual,
        iterations=iterations,
        message=message,
    )
end

function _pure_saturation(T::Float64, p::_Parameters, i::Int)
    pure = _Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
    ctx = _prepare(T, [1.0], pure)
    spin = _spinodals(ctx)
    length(spin) >= 2 || return nothing

    maximum_pressure = _at_eta(ctx, spin[1]).P
    minimum_pressure = _at_eta(ctx, spin[2]).P
    maximum_pressure > 0.0 && maximum_pressure > minimum_pressure ||
        return nothing
    interval = maximum_pressure - minimum_pressure
    margin = max(64.0 * eps(Float64) * maximum_pressure,
                 1e-7 * interval)
    upper = maximum_pressure - margin
    lower = max(minimum_pressure + margin, maximum_pressure * 1e-12)
    0.0 < lower < upper || return nothing

    function difference(P)
        densities = _pressure_roots(ctx, P; spinodals=spin)
        length(densities) >= 2 || return nothing
        liquid = _thermo(ctx, last(densities))
        vapor = _thermo(ctx, first(densities))
        liquid.rho_mol_m3 > vapor.rho_mol_m3 * (1.0 + 1e-6) ||
            return nothing
        return liquid.lnphi[1] - vapor.lnphi[1], densities
    end

    low_result = difference(lower)
    high_result = difference(upper)
    low_result === nothing && return nothing
    high_result === nothing && return nothing
    if signbit(low_result[1]) == signbit(high_result[1]) &&
       minimum_pressure <= 0.0
        for _ in 1:16
            lower *= 0.01
            lower > 1e-250 || break
            candidate = difference(lower)
            candidate === nothing && break
            low_result = candidate
            signbit(low_result[1]) != signbit(high_result[1]) && break
        end
    end
    signbit(low_result[1]) != signbit(high_result[1]) || return nothing
    qleft = log(lower)
    qright = log(upper)
    fleft = low_result[1]
    for iteration in 1:100
        q = 0.5 * qleft + 0.5 * qright
        P = exp(q)
        result = difference(P)
        result === nothing && return nothing
        residual, densities = result
        if abs(residual) <= 5e-9 ||
           (qright - qleft <= 1e-9 && abs(residual) <= 2e-7)
            return (
                P=P,
                rhoL=last(densities),
                rhoV=first(densities),
                residual=abs(residual),
                iterations=iteration,
            )
        end
        if signbit(residual) == signbit(fleft)
            qleft = q
            fleft = residual
        else
            qright = q
        end
    end
    return nothing
end

function _safe_saturation(T, p, i)
    try
        return _pure_saturation(T, p, i)
    catch err
        _numerical_error(err) || rethrow()
        return nothing
    end
end

function _logistic_pair(q::Float64)
    if q >= 0.0
        e = exp(-q)
        denominator = 1.0 + e
        return [inv(denominator), e / denominator]
    else
        e = exp(q)
        denominator = 1.0 + e
        return [e / denominator, inv(denominator)]
    end
end

function _logsumexp(a::Float64, b::Float64)
    high = max(a, b)
    return high + log(exp(a - high) + exp(b - high))
end

function _bubble_evaluation(ctxL, spinL, p, masses, q)
    all(isfinite, q) && abs(q[1]) <= 690.0 && abs(q[2]) <= 700.0 ||
        return nothing
    pressure = exp(q[1])
    y = _logistic_pair(q[2])
    all(v -> v > 0.0, y) || return nothing
    liquid = _branch(ctxL, pressure, masses, :liquid; spinodals=spinL)
    liquid === nothing && return nothing
    ctxV = _prepare(ctxL.T, y, p)
    vapor = _branch(ctxV, pressure, masses, :vapor)
    vapor === nothing && return nothing

    # A same-root solution with y=x also satisfies fugacity equations.
    # Require an actual liquid/vapor density separation.
    liquid.rho_mol_m3 > vapor.rho_mol_m3 * (1.0 + 1e-6) ||
        return nothing
    logweights = [
        log(ctxL.x[i]) + liquid.lnphi[i] - vapor.lnphi[i] for i in 1:2
    ]
    residual = [logweights[i] - log(y[i]) for i in 1:2]
    all(isfinite, residual) || return nothing
    return (
        P=pressure, y=y, liquid=liquid, vapor=vapor,
        r=residual, logweights=logweights,
    )
end

function _try_bubble_evaluation(ctxL, spinL, p, masses, q)
    try
        return _bubble_evaluation(ctxL, spinL, p, masses, q)
    catch err
        _numerical_error(err) || rethrow()
        return nothing
    end
end

_rnorm(result) = max(abs(result.r[1]), abs(result.r[2]))

function _jacobian_column(f, q, baseline, column)
    h = 2e-4
    plus = copy(q)
    minus = copy(q)
    plus[column] += h
    minus[column] -= h
    rp = f(plus)
    rm = f(minus)
    if rp !== nothing && rm !== nothing
        return ((rp.r[1] - rm.r[1]) / (2.0 * h),
                (rp.r[2] - rm.r[2]) / (2.0 * h))
    elseif rp !== nothing
        return ((rp.r[1] - baseline.r[1]) / h,
                (rp.r[2] - baseline.r[2]) / h)
    elseif rm !== nothing
        return ((baseline.r[1] - rm.r[1]) / h,
                (baseline.r[2] - rm.r[2]) / h)
    end
    return nothing
end

function _backtrack(f, q, step, previous_error)
    limiter = max(1.0, abs(step[1]) / 2.0, abs(step[2]) / 5.0)
    direction = step ./ limiter
    for power in 0:20
        fraction = 0.5^power
        candidate = q .+ fraction .* direction
        result = f(candidate)
        if result !== nothing
            candidate_error = _rnorm(result)
            if candidate_error < previous_error * (1.0 - 1e-4 * fraction) ||
               candidate_error <= 1e-8
                return candidate
            end
        end
    end
    return nothing
end

function _bubble_newton(f, initial)
    q = [initial[1], initial[2]]
    best_error = Inf
    for iteration in 1:80
        baseline = f(q)
        baseline === nothing && return nothing, iteration, best_error
        current_error = _rnorm(baseline)
        best_error = min(best_error, current_error)
        current_error <= 1e-8 && return baseline, iteration, current_error

        c1 = _jacobian_column(f, q, baseline, 1)
        c2 = _jacobian_column(f, q, baseline, 2)
        accepted = nothing
        if c1 !== nothing && c2 !== nothing
            j11, j21 = c1
            j12, j22 = c2
            determinant = j11 * j22 - j12 * j21
            determinant_scale = abs(j11 * j22) + abs(j12 * j21)
            if isfinite(determinant) &&
               abs(determinant) >
               64.0 * eps(Float64) * max(determinant_scale, 1e-16)
                r1, r2 = baseline.r
                step = [
                    (-r1 * j22 + r2 * j12) / determinant,
                    (-j11 * r2 + j21 * r1) / determinant,
                ]
                all(isfinite, step) &&
                    (accepted = _backtrack(f, q, step, current_error))
            end
        end
        if accepted === nothing
            l1, l2 = baseline.logweights
            # Successive substitution provides a second descent candidate.
            step = [
                _logsumexp(l1, l2),
                (l1 - l2) - q[2],
            ]
            accepted = _backtrack(f, q, step, current_error)
        end
        accepted === nothing && return nothing, iteration, best_error
        q = accepted
    end
    return nothing, 80, best_error
end

function _push_seed!(seeds, logpressure, logit)
    isfinite(logpressure) && isfinite(logit) &&
        abs(logpressure) <= 690.0 && abs(logit) <= 700.0 || return
    for existing in seeds
        if abs(existing[1] - logpressure) < 0.02 &&
           abs(existing[2] - logit) < 0.02
            return
        end
    end
    push!(seeds, (Float64(logpressure), Float64(logit)))
end

function _bubble_seeds(ctxL, spinL, p, masses)
    x = ctxL.x
    seeds = Tuple{Float64,Float64}[]
    saturation = [_safe_saturation(ctxL.T, p, i) for i in 1:2]
    known_pressures = Float64[]
    for state in saturation
        state === nothing || push!(known_pressures, state.P)
    end
    if saturation[1] !== nothing && saturation[2] !== nothing
        P = x[1] * saturation[1].P + x[2] * saturation[2].P
        logit = log(x[1] * saturation[1].P) -
                log(x[2] * saturation[2].P)
        _push_seed!(seeds, log(P), logit)
    end

    scale = R_GAS * ctxL.T * _density_scale(ctxL)
    trial_pressures = Float64[]
    if !isempty(known_pressures)
        smallest = minimum(known_pressures)
        append!(trial_pressures, [smallest * 0.001, smallest * 0.05, smallest])
    end
    append!(trial_pressures, scale .* [1e-5, 1e-3, 1e-2, 0.05])
    for pressure in trial_pressures
        try
            liquid = _branch(ctxL, pressure, masses, :liquid;
                             spinodals=spinL)
            liquid === nothing && continue
            liquid.eta > 0.04 || continue
            l1 = log(x[1]) + liquid.lnphi[1]
            l2 = log(x[2]) + liquid.lnphi[2]
            _push_seed!(seeds, log(pressure) + _logsumexp(l1, l2), l1 - l2)
        catch err
            _numerical_error(err) || rethrow()
        end
    end

    original = copy(seeds)
    for seed in original[1:min(length(original), 4)]
        for factor in (0.35, 0.7, 1.5)
            _push_seed!(seeds, seed[1] + log(factor), seed[2])
        end
    end
    composition_logit = log(x[1]) - log(x[2])
    for factor in (1e-4, 1e-3, 1e-2, 0.05, 0.15)
        for shift in (0.0, 2.0, -2.0)
            _push_seed!(seeds, log(scale * factor), composition_logit + shift)
        end
    end
    return seeds[1:min(length(seeds), 28)]
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute a binary isothermal bubble point from equality of component fugacities.
Exact pure endpoints are solved as pure-fluid saturation problems.
A calculation without distinct coexisting phases returns `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, parameters = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires a two-component parameter set."))
    masses = _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        component = x[1] == 0.0 ? 2 : 1
        saturation = _safe_saturation(T, parameters, component)
        saturation === nothing &&
            return _bubble_failure(x, "No distinct pure-fluid saturation state.")
        return (
            P_Pa=saturation.P,
            y_vapor=copy(x),
            rho_liquid_mol_m3=saturation.rhoL,
            rho_vapor_mol_m3=saturation.rhoV,
            converged=true,
            fugacity_log_residual=saturation.residual,
            iterations=saturation.iterations,
            message="",
        )
    end

    try
        ctxL = _prepare(T, x, parameters)
        spinL = _spinodals(ctxL)
        seeds = _bubble_seeds(ctxL, spinL, parameters, masses)
        f = q -> _try_bubble_evaluation(ctxL, spinL, parameters, masses, q)
        best_error = Inf
        total_iterations = 0
        for seed in seeds
            solution, iterations, error = _bubble_newton(f, seed)
            total_iterations += iterations
            best_error = min(best_error, error)
            if solution !== nothing
                return (
                    P_Pa=solution.P,
                    y_vapor=copy(solution.y),
                    rho_liquid_mol_m3=solution.liquid.rho_mol_m3,
                    rho_vapor_mol_m3=solution.vapor.rho_mol_m3,
                    converged=true,
                    fugacity_log_residual=_rnorm(solution),
                    iterations=total_iterations,
                    message="",
                )
            end
        end
        return _bubble_failure(
            x, "No converged bubble point with distinct liquid and vapor phases.";
            residual=best_error, iterations=total_iterations,
        )
    catch err
        _numerical_error(err) || rethrow()
        return _bubble_failure(x, sprint(showerror, err))
    end
end