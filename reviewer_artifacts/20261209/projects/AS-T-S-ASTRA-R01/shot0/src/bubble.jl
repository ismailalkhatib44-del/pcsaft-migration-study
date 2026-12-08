function _binary_composition(logit)
    if logit >= 0
        e = exp(-logit)
        second = e / (1 + e)
        return [1 - second, second]
    else
        e = exp(logit)
        first = e / (1 + e)
        return [first, 1 - first]
    end
end

function _logsum2(a, b)
    largest = max(a, b)
    return largest + log(exp(a - largest) + exp(b - largest))
end

_bubble_norm(result) = max(abs(result.F[1]), abs(result.F[2]))

function _bubble_evaluation(logpressure, logit, T, x, p, liquid_kernel, liquid_branches)
    abs(logit) <= 60 || return nothing
    pressure = exp(logpressure)
    isfinite(pressure) && pressure > 0 || return nothing
    liquid_roots = _eta_roots(liquid_kernel, pressure, liquid_branches)
    isempty(liquid_roots) && return nothing

    y = _binary_composition(logit)
    all(v -> v > 0, y) || return nothing
    vapor_kernel = _kernel(T, y, p)
    vapor_branches = _branches(vapor_kernel)
    vapor_roots = _eta_roots(vapor_kernel, pressure, vapor_branches)
    isempty(vapor_roots) && return nothing

    liquid_number_density = last(liquid_roots) / liquid_kernel.c[4]
    vapor_number_density = first(vapor_roots) / vapor_kernel.c[4]
    # Explicitly exclude the identical-phase solution of the fugacity equations.
    liquid_number_density > vapor_number_density * (1 + 1.0e-6) || return nothing

    liquid = _chemical(liquid_kernel, liquid_number_density, x, p)
    vapor = _chemical(vapor_kernel, vapor_number_density, y, p)
    residual = (
        log(x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
        log(x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2],
    )
    all(isfinite, residual) || return nothing
    return (
        F = residual,
        P = pressure,
        y = y,
        rl = liquid_number_density / NUMBER_PER_MOLAR_DENSITY,
        rv = vapor_number_density / NUMBER_PER_MOLAR_DENSITY,
    )
end

function _try_bubble_evaluation(args...)
    try
        return _bubble_evaluation(args...)
    catch exception
        if exception isa CalculationError || exception isa DomainError
            return nothing
        end
        rethrow()
    end
end

function _bubble_attempt(logpressure, logit, T, x, p, liquid_kernel, liquid_branches)
    evaluate(u, t) = _try_bubble_evaluation(u, t, T, x, p, liquid_kernel, liquid_branches)
    current = evaluate(logpressure, logit)
    current === nothing && return nothing

    for iteration in 1:65
        norm0 = _bubble_norm(current)
        if norm0 < 1.0e-8
            # Independently check the two pressure reconstructions.
            pl = evaluate_pressure(T, current.rl, x, p.m, p.sigma, p.epsilon, p.kij).P_Pa
            pv = evaluate_pressure(T, current.rv, current.y, p.m, p.sigma, p.epsilon, p.kij).P_Pa
            tolerance = max(1.0e-4, 3.0e-8 * current.P)
            if abs(pl - current.P) <= tolerance && abs(pv - current.P) <= tolerance
                return (
                    P_Pa = current.P,
                    y_vapor = current.y ./ sum(current.y),
                    rho_liquid_mol_m3 = current.rl,
                    rho_vapor_mol_m3 = current.rv,
                    converged = true,
                    log_fugacity_residual = norm0,
                    iterations = iteration,
                )
            end
            return nothing
        end

        step = 1.0e-4
        columns = Vector{NTuple{2, Float64}}()
        for variable in 1:2
            du = variable == 1 ? step : 0.0
            dt = variable == 2 ? step : 0.0
            plus = evaluate(logpressure + du, logit + dt)
            minus = evaluate(logpressure - du, logit - dt)
            if plus !== nothing && minus !== nothing
                push!(columns, ((plus.F[1] - minus.F[1]) / (2 * step),
                                (plus.F[2] - minus.F[2]) / (2 * step)))
            elseif plus !== nothing
                push!(columns, ((plus.F[1] - current.F[1]) / step,
                                (plus.F[2] - current.F[2]) / step))
            elseif minus !== nothing
                push!(columns, ((current.F[1] - minus.F[1]) / step,
                                (current.F[2] - minus.F[2]) / step))
            else
                push!(columns, (NaN, NaN))
            end
        end

        directions = NTuple{2, Float64}[]
        first_column, second_column = columns
        determinant = first_column[1] * second_column[2] -
                      second_column[1] * first_column[2]
        if isfinite(determinant) && abs(determinant) > 1.0e-14
            f1, f2 = current.F
            du = (-f1 * second_column[2] + second_column[1] * f2) / determinant
            dt = (first_column[2] * f1 - first_column[1] * f2) / determinant
            if isfinite(du) && isfinite(dt)
                push!(directions, (du, dt))
            end
        end

        # Successive-substitution direction as a fallback for a poor Jacobian.
        logw1 = log(current.y[1]) + current.F[1]
        logw2 = log(current.y[2]) + current.F[2]
        push!(directions, (_logsum2(logw1, logw2), current.F[1] - current.F[2]))

        accepted = false
        for direction in directions
            du, dt = direction
            scale = max(1.0, abs(du) / 1.5, abs(dt) / 4.0)
            du /= scale
            dt /= scale
            fraction = 1.0
            for backtrack in 1:18
                proposal_u = logpressure + fraction * du
                proposal_t = logit + fraction * dt
                proposal = evaluate(proposal_u, proposal_t)
                if proposal !== nothing &&
                   _bubble_norm(proposal) < norm0 * (1 - 1.0e-4 * fraction)
                    logpressure, logit = proposal_u, proposal_t
                    current = proposal
                    accepted = true
                    break
                end
                fraction /= 2
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(message)
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false,
        message = message,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid equilibrium with prescribed liquid
composition. Both component fugacities and both phase pressures are checked.
Pure endpoints use pure-fluid saturation. Failure returns `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    length(p.m) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components."))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)

    try
        if x[1] == 0 || x[2] == 0
            component = x[1] == 0 ? 2 : 1
            pure = Parameters([p.m[component]], [p.sigma[component]],
                              [p.epsilon[component]], zeros(1, 1))
            saturation = _coexistence(_kernel(T, [1.0], pure))
            saturation === nothing &&
                return _bubble_failure("No distinct pure-fluid saturation phases were found.")
            return (
                P_Pa = saturation.P_Pa,
                y_vapor = copy(x),
                rho_liquid_mol_m3 = saturation.rho_liquid_mol_m3,
                rho_vapor_mol_m3 = saturation.rho_vapor_mol_m3,
                converged = true,
            )
        end

        liquid_kernel = _kernel(T, x, p)
        liquid_branches = _branches(liquid_kernel)
        congruent = _coexistence(liquid_kernel, liquid_branches)
        seeds = NTuple{2, Float64}[]
        logit_x = log(x[1]) - log(x[2])

        if congruent !== nothing
            rl = congruent.rho_liquid_mol_m3 * NUMBER_PER_MOLAR_DENSITY
            rv = congruent.rho_vapor_mol_m3 * NUMBER_PER_MOLAR_DENSITY
            cl = _chemical(liquid_kernel, rl, x, p)
            cv = _chemical(liquid_kernel, rv, x, p)
            logit_guess = logit_x + cl.lnphi[1] - cv.lnphi[1] -
                          cl.lnphi[2] + cv.lnphi[2]
            push!(seeds, (log(congruent.P_Pa), clamp(logit_guess, -55.0, 55.0)))
            # Usually this first, equation-derived seed is sufficient.
            result = _bubble_attempt(seeds[1]..., T, x, p, liquid_kernel, liquid_branches)
            result !== nothing && return result
            push!(seeds, (log(congruent.P_Pa * 0.6), clamp(logit_guess, -55.0, 55.0)))
            push!(seeds, (log(congruent.P_Pa * 1.7), clamp(logit_guess, -55.0, 55.0)))
        end

        # Parameter-derived initialization, including supercritical components.
        # The fallback pressure scale is only a starting guess, never a result.
        reference_pressures = zeros(2)
        for i in 1:2
            pure = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
            pure_kernel = _kernel(T, [1.0], pure)
            pure_saturation = _coexistence(pure_kernel)
            reference_pressures[i] = pure_saturation === nothing ?
                                    0.02 * _qscale(pure_kernel) : pure_saturation.P_Pa
        end
        pressure_guess = sum(x .* reference_pressures)
        logit_guess = logit_x + log(reference_pressures[1]) - log(reference_pressures[2])
        push!(seeds, (log(pressure_guess), clamp(logit_guess, -55.0, 55.0)))
        push!(seeds, (log(pressure_guess), logit_x))

        for seed in seeds
            result = _bubble_attempt(seed..., T, x, p, liquid_kernel, liquid_branches)
            result !== nothing && return result
        end

        base_pressure = congruent === nothing ? pressure_guess : congruent.P_Pa
        for multiplier in (0.25, 0.5, 1.0, 2.0, 4.0), shift in (-3.0, 0.0, 3.0)
            result = _bubble_attempt(
                log(base_pressure * multiplier),
                clamp(logit_guess + shift, -55.0, 55.0),
                T, x, p, liquid_kernel, liquid_branches,
            )
            result !== nothing && return result
        end
        return _bubble_failure(
            "No distinct vapor-liquid bubble point converged; the state may be outside the two-phase region."
        )
    catch exception
        if exception isa CalculationError || exception isa DomainError
            return _bubble_failure(sprint(showerror, exception))
        end
        rethrow()
    end
end