# Logarithmic dilute coverage and linear dense coverage are combined.
# Spinodal locations then partition each isotherm into monotone intervals.
const ETA_GRID = sort!(unique(vcat(
    [0.0],
    exp.(collect(range(log(1.0e-14), log(0.05); length = 120))),
    collect(range(0.001, ETA_MAX; length = 480)),
)))

function bisect_zero(f, left, right)
    fl = f(left)
    fr = f(right)
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) != signbit(fr) ||
        throw(ArgumentError("Bisection requires a sign-changing bracket."))
    for iteration in 1:90
        mid = (left + right) / 2.0
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("Nonfinite root residual."))
        if fm == 0.0 || right - left <= 8.0 * eps(Float64) * max(abs(mid), 1.0e-6)
            return mid
        end
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
        end
    end
    return (left + right) / 2.0
end

function isotherm_boundaries(prepared)
    spins = Float64[]
    old_eta = 0.0
    old_slope = 1.0
    for eta in ETA_GRID
        eta == 0.0 && continue
        slope = density_quantities(eta, prepared).slope
        isfinite(slope) ||
            throw(ErrorException("Nonfinite isotherm derivative within the packing domain."))
        if slope == 0.0
            push!(spins, eta)
        elseif old_slope != 0.0 && signbit(slope) != signbit(old_slope)
            spin = bisect_zero(e -> density_quantities(e, prepared).slope, old_eta, eta)
            push!(spins, spin)
        end
        old_eta = eta
        old_slope = slope
    end
    sort!(spins)
    result = [0.0]
    for spin in spins
        if spin - result[end] > 1.0e-12 * max(spin, 1.0e-6)
            push!(result, spin)
        end
    end
    result[end] < ETA_MAX && push!(result, ETA_MAX)
    return result
end

function refine_pressure(target, prepared, left, right)
    eta = clamp(target, left, right)
    if !(left < eta < right)
        eta = (left + right) / 2.0
    end
    best_eta = eta
    best_error = Inf
    for iteration in 1:100
        q = density_quantities(eta, prepared)
        f = q.scaled_pressure - target
        if abs(f) < best_error
            best_error = abs(f)
            best_eta = eta
        end
        tolerance = max(2.0e-12 * abs(target),
                        3.0e-14 * max(abs(eta), 1.0e-8))
        abs(f) <= tolerance && return eta

        if f > 0.0
            right = eta
        else
            left = eta
        end
        if right - left <= 8.0 * eps(Float64) * max(abs(eta), 1.0e-8)
            return best_eta
        end

        proposal = eta - f / q.slope
        if !isfinite(proposal) || !(left < proposal < right) || proposal == eta
            proposal = (left + right) / 2.0
        end
        eta = proposal
    end
    return best_eta
end

function density_roots(T, P, prepared, boundaries)
    target = P * prepared.beta / (R * T)
    roots = NamedTuple[]
    for i in 1:(length(boundaries) - 1)
        left = boundaries[i]
        right = boundaries[i + 1]
        density_quantities((left + right) / 2.0, prepared).slope > 0.0 || continue
        fl = density_quantities(left, prepared).scaled_pressure - target
        fr = density_quantities(right, prepared).scaled_pressure - target
        fl <= 0.0 && fr >= 0.0 || continue
        eta = refine_pressure(target, prepared, left, right)
        q = density_quantities(eta, prepared)
        rho = eta / prepared.beta
        residual = abs(rho * R * T * q.Z - P)
        if rho > 0.0 && q.Z > 0.0 && q.slope > 0.0 &&
           residual <= 1.0e-7 * P + 1.0e-4
            if isempty(roots) || abs(eta - roots[end].eta) > 1.0e-10 * max(eta, 1.0e-10)
                push!(roots, (
                    eta = eta,
                    rho = rho,
                    alpha = q.alpha,
                    Z = q.Z,
                    slope = q.slope,
                ))
            end
        end
    end
    return roots
end

function select_root(roots, phase)
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best = first(roots)
    best_g = gibbs_reduced(best)
    for root in roots
        g = gibbs_reduced(root)
        if g < best_g
            best = root
            best_g = g
        end
    end
    return best
end

function logsumtwo(a, b)
    c = max(a, b)
    return c + log(exp(a - c) + exp(b - c))
end

function logistic_composition(v)
    if v >= 0.0
        t = exp(-v)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(v)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function bubble_failure(x, message)
    return (
        P_Pa = NaN,
        y_vapor = copy(x),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false,
        reason = message,
    )
end

# Unknowns: logarithm of pressure and logarithm of y1/y2.
# The density-gap condition excludes the identically satisfied single-phase root.
function bubble_trial(T, x, parameters, prepared_L, boundaries_L, u, v)
    isfinite(u) && isfinite(v) && abs(v) < 650.0 || return nothing
    P = exp(u)
    isfinite(P) && P > 0.0 || return nothing
    y = logistic_composition(v)
    roots_L = density_roots(T, P, prepared_L, boundaries_L)
    isempty(roots_L) && return nothing
    liquid = last(roots_L)
    prepared_V = prepare(T, y, parameters)
    roots_V = density_roots(T, P, prepared_V, isotherm_boundaries(prepared_V))
    isempty(roots_V) && return nothing
    vapor = first(roots_V)
    liquid.rho > vapor.rho * 1.0001 || return nothing

    lnL = log_fugacity(T, liquid.rho, x, parameters, liquid.alpha, liquid.Z)
    lnV = log_fugacity(T, vapor.rho, y, parameters, vapor.alpha, vapor.Z)
    all(isfinite, lnL) && all(isfinite, lnV) || return nothing
    F = (log(x[1]) + lnL[1] - log(y[1]) - lnV[1],
         log(x[2]) + lnL[2] - log(y[2]) - lnV[2])
    error = max(abs(F[1]), abs(F[2]))
    return (
        P = P, y = y, liquid = liquid, vapor = vapor,
        F = F, error = error,
    )
end

function bubble_step(T, x, parameters, prepared_L, boundaries_L, u, v, current, du, dv)
    isfinite(du) && isfinite(dv) || return nothing
    scale = min(1.0, 1.5 / max(abs(du), 1.0e-30),
                3.0 / max(abs(dv), 1.0e-30))
    du *= scale
    dv *= scale
    damping = 1.0
    for attempt in 1:15
        un = u + damping * du
        vn = v + damping * dv
        trial = bubble_trial(T, x, parameters, prepared_L, boundaries_L, un, vn)
        if trial !== nothing &&
           (trial.error < current.error * (1.0 - 1.0e-4 * damping) ||
            trial.error < 2.0e-9)
            return (u = un, v = vn, point = trial)
        end
        damping *= 0.5
    end
    return nothing
end

function bubble_newton(T, x, parameters, prepared_L, boundaries_L, u, v)
    current = bubble_trial(T, x, parameters, prepared_L, boundaries_L, u, v)
    current === nothing && return nothing

    for iteration in 1:70
        current.error < 2.0e-9 && return current
        J = zeros(2, 2)
        valid_jacobian = true
        h = 2.0e-4
        for column in 1:2
            up = u + (column == 1 ? h : 0.0)
            um = u - (column == 1 ? h : 0.0)
            vp = v + (column == 2 ? h : 0.0)
            vm = v - (column == 2 ? h : 0.0)
            plus = bubble_trial(T, x, parameters, prepared_L, boundaries_L, up, vp)
            minus = bubble_trial(T, x, parameters, prepared_L, boundaries_L, um, vm)
            if plus !== nothing && minus !== nothing
                for row in 1:2
                    J[row, column] = (plus.F[row] - minus.F[row]) / (2.0 * h)
                end
            elseif plus !== nothing
                for row in 1:2
                    J[row, column] = (plus.F[row] - current.F[row]) / h
                end
            elseif minus !== nothing
                for row in 1:2
                    J[row, column] = (current.F[row] - minus.F[row]) / h
                end
            else
                valid_jacobian = false
                break
            end
        end

        next = nothing
        determinant = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
        if valid_jacobian && all(isfinite, J) && abs(determinant) > 1.0e-12
            f1, f2 = current.F
            du = (-f1 * J[2, 2] + J[1, 2] * f2) / determinant
            dv = (J[2, 1] * f1 - J[1, 1] * f2) / determinant
            next = bubble_step(T, x, parameters, prepared_L, boundaries_L,
                               u, v, current, du, dv)
        end

        if next === nothing
            # Successive-substitution direction is useful far from a Newton basin.
            l1 = log(current.y[1]) + current.F[1]
            l2 = log(current.y[2]) + current.F[2]
            du = logsumtwo(l1, l2)
            dv = current.F[1] - current.F[2]
            next = bubble_step(T, x, parameters, prepared_L, boundaries_L,
                               u, v, current, du, dv)
        end
        next === nothing && return nothing
        u = next.u
        v = next.v
        current = next.point
    end
    return current.error < 2.0e-9 ? current : nothing
end

function bubble_result(point, masses, x)
    return (
        P_Pa = point.P,
        y_vapor = point.y ./ sum(point.y),
        rho_liquid_mol_m3 = point.liquid.rho,
        rho_vapor_mol_m3 = point.vapor.rho,
        rho_liquid_mass_kg_m3 = point.liquid.rho * sum(x .* masses) / 1000.0,
        rho_vapor_mass_kg_m3 = point.vapor.rho * sum(point.y .* masses) / 1000.0,
        fugacity_log_residual = point.error,
        converged = true,
    )
end

function saturation_trial(T, P, prepared, boundaries)
    roots = density_roots(T, P, prepared, boundaries)
    length(roots) >= 2 || return nothing
    vapor = first(roots)
    liquid = last(roots)
    liquid.rho > vapor.rho * 1.0001 || return nothing
    f = gibbs_reduced(liquid) - gibbs_reduced(vapor)
    return (P = P, liquid = liquid, vapor = vapor, f = f)
end

# Pure fluid, or binary endpoint with only one nonzero mole fraction.
function saturation_point(T, x, prepared, boundaries, masses)
    length(boundaries) >= 4 ||
        return bubble_failure(x, "No separate liquid and vapor branches at this temperature.")
    scale = R * T / prepared.beta
    extrema = [density_quantities(e, prepared).scaled_pressure
               for e in boundaries[2:(end - 1)]]
    maximum(extrema) > 0.0 ||
        return bubble_failure(x, "No positive-pressure coexistence interval.")
    upper = maximum(extrema) * scale * (1.0 - 1.0e-9)
    lower = max(upper * 1.0e-12, 1.0e-12)
    previous = nothing
    previous_u = log(lower)
    for u in range(log(lower), log(upper); length = 180)
        point = saturation_trial(T, exp(u), prepared, boundaries)
        point === nothing && continue
        if abs(point.f) < 2.0e-9
            result = (P = point.P, y = copy(x), liquid = point.liquid,
                      vapor = point.vapor, error = abs(point.f))
            return bubble_result(result, masses, x)
        end
        if previous !== nothing && signbit(point.f) != signbit(previous.f)
            left = previous_u
            right = u
            fl = previous.f
            best = point
            for iteration in 1:90
                mid = (left + right) / 2.0
                trial = saturation_trial(T, exp(mid), prepared, boundaries)
                trial === nothing &&
                    return bubble_failure(x, "Coexistence bracket lost a phase branch.")
                best = trial
                if abs(trial.f) < 2.0e-9
                    result = (P = trial.P, y = copy(x), liquid = trial.liquid,
                              vapor = trial.vapor, error = abs(trial.f))
                    return bubble_result(result, masses, x)
                end
                if signbit(trial.f) == signbit(fl)
                    left = mid
                    fl = trial.f
                else
                    right = mid
                end
            end
            return bubble_failure(x, "Saturation residual did not converge.")
        end
        previous = point
        previous_u = u
    end
    return bubble_failure(x, "No saturation pressure bracket was found.")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point from component fugacity equality.
The solver uses explicit parameters only, normalized vapor compositions,
stable density branches, and a nonzero liquid/vapor density gap.
A failed search returns `converged=false` and an explanatory `reason`.
Pure fluids and binary endpoints are handled as saturation calculations.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, parameters = validate_parameters(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    masses = validate_masses(molar_mass_g_mol, length(x))
    prepared_L = prepare(T, x, parameters)
    boundaries_L = isotherm_boundaries(prepared_L)

    if length(x) == 1 || any(iszero, x)
        return saturation_point(T, x, prepared_L, boundaries_L, masses)
    end

    scale = R * T / prepared_L.beta

    # EOS-derived initial vapor composition and pressure. No compound-specific
    # critical properties, vapor-pressure correlations, or reference rows enter.
    for fraction in (1.0e-6, 1.0e-5, 1.0e-4, 1.0e-3, 3.0e-3,
                     1.0e-2, 3.0e-2, 0.1, 0.2, 0.4, 0.8, 1.5)
        P = scale * fraction
        roots_L = density_roots(T, P, prepared_L, boundaries_L)
        isempty(roots_L) && continue
        liquid = last(roots_L)
        lnL = log_fugacity(T, liquid.rho, x, parameters, liquid.alpha, liquid.Z)
        all(isfinite, lnL) || continue
        l1 = log(x[1]) + lnL[1]
        l2 = log(x[2]) + lnL[2]
        v = l1 - l2
        u = log(P)
        estimate_u = u + logsumtwo(l1, l2)

        for initial_u in (estimate_u, u)
            point = bubble_newton(T, x, parameters, prepared_L, boundaries_L,
                                  initial_u, v)
            point !== nothing && return bubble_result(point, masses, x)
        end
    end

    # Alternative basins for strongly asymmetric or unusual parameter sets.
    for fraction in (0.003, 0.01, 0.03, 0.1, 0.3, 0.6)
        u = log(scale * fraction)
        for y1 in (0.99, 0.01, 0.9, 0.1, 0.5)
            v = log(y1 / (1.0 - y1))
            point = bubble_newton(T, x, parameters, prepared_L, boundaries_L, u, v)
            point !== nothing && return bubble_result(point, masses, x)
        end
    end

    return bubble_failure(x,
        "No distinct liquid-vapor fugacity-equilibrium solution converged; " *
        "the temperature/composition may be outside the bubble envelope.")
end