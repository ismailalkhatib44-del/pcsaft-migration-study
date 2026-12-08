# Fixed-temperature binary bubble points.
# Unknowns are log pressure and the logarithm of y1/y2. Density inversions
# select the high-density liquid root and low-density vapor root.

function _single_component(par, i)
    return Parameters([par.m[i]], [par.sigma[i]], [par.epsilon[i]], zeros(1, 1))
end

function _separate_phases(liquid, vapor)
    return liquid.rho > vapor.rho * (1.0 + PHASE_SEPARATION)
end

function _saturation_residual(p, branches, logP)
    P = exp(logP)
    roots = _density_roots(p, branches, P)
    length(roots) >= 2 || return nothing
    vapor, liquid = first(roots), last(roots)
    _separate_phases(liquid, vapor) || return nothing
    f = _gibbs_reduced(liquid) - _gibbs_reduced(vapor)
    isfinite(f) || return nothing
    return (logP=logP, P=P, f=f, liquid=liquid, vapor=vapor)
end

function _saturation_result(point)
    return (P=point.P, liquid=point.liquid, vapor=point.vapor,
            residual=abs(point.f))
end

function _pure_saturation(T, par)
    p = _check_prepared(_prepare(T, [1.0], par))
    branches = _scan_branches(p)
    length(branches) >= 2 || return nothing

    vapor_branch = first(branches)
    liquid_branch = last(branches)
    pmin = max(0.0, vapor_branch.plo, liquid_branch.plo)
    pmax = min(vapor_branch.phi, liquid_branch.phi)
    pmax > pmin && pmax > 0.0 || return nothing

    width = pmax - pmin
    low = pmin > 0.0 ? pmin + 1.0e-8 * width : pmax * 1.0e-12
    high = pmax - 1.0e-8 * width
    high > low > 0.0 || return nothing

    previous = nothing
    left = nothing
    right = nothing
    for lp in range(log(low), log(high); length=65)
        current = _saturation_residual(p, branches, lp)
        current === nothing && continue
        abs(current.f) <= 1.0e-10 && return _saturation_result(current)
        if previous !== nothing && signbit(previous.f) != signbit(current.f)
            left, right = previous, current
            break
        end
        previous = current
    end
    left === nothing && return nothing

    best = abs(left.f) <= abs(right.f) ? left : right
    for iteration in 1:90
        lp = left.logP + 0.5 * (right.logP - left.logP)
        (lp == left.logP || lp == right.logP) && break
        current = _saturation_residual(p, branches, lp)
        current === nothing && return nothing
        if abs(current.f) < abs(best.f)
            best = current
        end
        abs(current.f) <= 1.0e-10 && return _saturation_result(current)
        if signbit(current.f) == signbit(left.f)
            left = current
        else
            right = current
        end
    end
    return abs(best.f) <= BUBBLE_TOL ? _saturation_result(best) : nothing
end

function _try_pure_saturation(T, par)
    try
        return _pure_saturation(T, par)
    catch err
        if err isa ConvergenceError || err isa DomainError
            return nothing
        end
        rethrow()
    end
end

# Both fractions and their logarithms remain usable for very dilute components.
function _logistic_pair(u)
    if u >= 0.0
        t = exp(-u)
        l = log1p(t)
        return ([1.0 / (1.0 + t), t / (1.0 + t)], [-l, -u - l])
    else
        t = exp(u)
        l = log1p(t)
        return ([t / (1.0 + t), 1.0 / (1.0 + t)], [u - l, -l])
    end
end

function _bubble_evaluator(T, x, par, liquid_p, liquid_branches)
    logx = log.(x)
    cache = Dict{Float64, Any}()

    function residual(q)
        all(isfinite, q) || return nothing
        abs(q[1]) < 650.0 && abs(q[2]) < 650.0 || return nothing
        P = exp(q[1])
        y, logy = _logistic_pair(q[2])
        all(t -> t > 0.0, y) || return nothing

        try
            lr = _density_roots(liquid_p, liquid_branches, P)
            isempty(lr) && return nothing
            liquid = last(lr)

            context = get(cache, q[2], nothing)
            if context === nothing
                vp = _check_prepared(_prepare(T, y, par))
                vb = _scan_branches(vp)
                context = (p=vp, branches=vb)
                length(cache) > 160 && empty!(cache)
                cache[q[2]] = context
            end
            vr = _density_roots(context.p, context.branches, P)
            isempty(vr) && return nothing
            vapor = first(vr)
            _separate_phases(liquid, vapor) || return nothing

            lc = _chemical(T, liquid.rho, x, par, liquid.a, liquid.Z)
            vc = _chemical(T, vapor.rho, y, par, vapor.a, vapor.Z)
            F = [logx[i] + lc.lnphi[i] - logy[i] - vc.lnphi[i]
                 for i in 1:2]
            all(isfinite, F) || return nothing
            return (F=F, P=P, y=y, liquid=liquid, vapor=vapor)
        catch err
            if err isa ConvergenceError || err isa DomainError
                return nothing
            end
            rethrow()
        end
    end
    return residual
end

# Solve J * step = -f with scaling. This small solver uses Julia Base only.
function _solve_two(J, f)
    scale = maximum(abs, J)
    isfinite(scale) && scale > 0.0 || return nothing
    a, b = J[1, 1] / scale, J[1, 2] / scale
    c, d = J[2, 1] / scale, J[2, 2] / scale
    det = a * d - b * c
    abs(det) > 1.0e-14 || return nothing
    r1, r2 = -f[1] / scale, -f[2] / scale
    step = [(r1 * d - b * r2) / det, (a * r2 - c * r1) / det]
    return all(isfinite, step) ? step : nothing
end

function _regularized_step(J, f)
    scale = maximum(abs, J)
    isfinite(scale) && scale > 0.0 || return nothing
    a, b = J[1, 1] / scale, J[1, 2] / scale
    c, d = J[2, 1] / scale, J[2, 2] / scale
    r1, r2 = f[1] / scale, f[2] / scale
    damping = 1.0e-5
    H = [a * a + c * c + damping  a * b + c * d;
         a * b + c * d            b * b + d * d + damping]
    g = [a * r1 + c * r2, b * r1 + d * r2]
    return _solve_two(H, g)
end

function _bubble_newton(q_start, evaluate)
    q = copy(q_start)
    current = evaluate(q)
    current === nothing && return nothing

    for iteration in 1:55
        err = maximum(abs, current.F)
        err <= BUBBLE_TOL && return current
        J = zeros(2, 2)

        for k in 1:2
            h = k == 1 ? 1.0e-4 : 1.0e-4 * max(1.0, abs(q[2]))
            found = false
            for retry in 1:5
                qp, qm = copy(q), copy(q)
                qp[k] += h
                qm[k] -= h
                plus, minus = evaluate(qp), evaluate(qm)
                if plus !== nothing && minus !== nothing
                    for i in 1:2
                        J[i, k] = (plus.F[i] - minus.F[i]) / (2.0 * h)
                    end
                    found = true
                elseif plus !== nothing
                    for i in 1:2
                        J[i, k] = (plus.F[i] - current.F[i]) / h
                    end
                    found = true
                elseif minus !== nothing
                    for i in 1:2
                        J[i, k] = (current.F[i] - minus.F[i]) / h
                    end
                    found = true
                end
                found && break
                h *= 0.1
            end
            found || return nothing
        end
        all(isfinite, J) || return nothing

        directions = Any[_solve_two(J, current.F),
                         _regularized_step(J, current.F)]
        accepted = false
        for direction in directions
            direction === nothing && continue
            factor = min(1.0,
                         2.0 / max(abs(direction[1]), eps(Float64)),
                         4.0 / max(abs(direction[2]), eps(Float64)))
            step = direction .* factor
            for backtrack in 0:18
                alpha = 0.5^backtrack
                trialq = q .+ alpha .* step
                trial = evaluate(trialq)
                trial === nothing && continue
                trialerr = maximum(abs, trial.F)
                if trialerr <= BUBBLE_TOL ||
                   trialerr < err * (1.0 - 1.0e-4 * alpha)
                    q = trialq
                    current = trial
                    accepted = true
                    break
                end
            end
            accepted && break
        end
        accepted || return nothing
    end

    return maximum(abs, current.F) <= BUBBLE_TOL ? current : nothing
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _bubble_result(point)
    return (P_Pa=point.P, y_vapor=point.y ./ sum(point.y),
            rho_liquid_mol_m3=point.liquid.rho,
            rho_vapor_mol_m3=point.vapor.rho,
            log_fugacity_residual=maximum(abs, point.F),
            converged=true)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find a binary isothermal bubble point by equating component fugacities.
Returns pressure, vapor composition, both molar densities, and converged.
Pure-composition binary endpoints are handled by pure-fluid saturation.
No coexistence solution, unresolved critical states, and numerical exhaustion
return converged=false with NaN outputs and an explanatory message.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, par = _input_model(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _mass_vector(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        index = x[1] == 0.0 ? 2 : 1
        sat = _try_pure_saturation(T, _single_component(par, index))
        sat === nothing &&
            return _bubble_failure("no resolved pure-fluid saturation at this temperature")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.liquid.rho,
                rho_vapor_mol_m3=sat.vapor.rho,
                log_fugacity_residual=sat.residual, converged=true)
    end

    liquid_p = _check_prepared(_prepare(T, x, par))
    liquid_branches = try
        _scan_branches(liquid_p)
    catch err
        if err isa ConvergenceError || err isa DomainError
            return _bubble_failure("could not establish liquid density branches")
        end
        rethrow()
    end

    estimates = zeros(2)
    for i in 1:2
        pure = _single_component(par, i)
        sat = _try_pure_saturation(T, pure)
        if sat === nothing
            pp = _check_prepared(_prepare(T, [1.0], pure))
            # Numerical starting scale only; not a replacement EOS correlation.
            estimates[i] = 0.05 * R * T / pp.scale
        else
            estimates[i] = sat.P
        end
    end

    P0 = sum(x .* estimates)
    u0 = log(x[1]) + log(estimates[1]) -
         log(x[2]) - log(estimates[2])
    natural_pressure = R * T / liquid_p.scale
    candidates = Float64[P0, 0.3 * P0, 3.0 * P0, 0.1 * P0, 10.0 * P0]
    if length(liquid_branches) >= 2
        pvmax = first(liquid_branches).phi
        for f in (0.02, 0.1, 0.4, 0.8)
            pvmax > 0.0 && push!(candidates, f * pvmax)
        end
    end
    for f in (1.0e-6, 1.0e-4, 1.0e-2, 0.1)
        push!(candidates, f * natural_pressure)
    end
    lastbranch = last(liquid_branches)
    if lastbranch.plo > 0.0
        push!(candidates, lastbranch.plo * 1.01)
        push!(candidates, lastbranch.plo * 1.2)
    end

    pressures = Float64[]
    for P in candidates
        if isfinite(P) && P > 0.0 &&
           P > lastbranch.plo && P < lastbranch.phi &&
           all(q -> abs(log(P / q)) > 1.0e-6, pressures)
            push!(pressures, P)
        end
    end
    isempty(pressures) &&
        return _bubble_failure("no admissible starting pressure for the liquid branch")

    evaluate = _bubble_evaluator(T, x, par, liquid_p, liquid_branches)
    starts = Vector{Float64}[]
    push!(starts, [log(pressures[1]), clamp(u0, -600.0, 600.0)])

    for P in pressures
        roots = _density_roots(liquid_p, liquid_branches, P)
        isempty(roots) && continue
        liquid = last(roots)
        chem = _chemical(T, liquid.rho, x, par, liquid.a, liquid.Z)
        # Ideal-vapor estimate constructed from the liquid fugacities.
        uideal = log(x[1]) + chem.lnphi[1] - log(x[2]) - chem.lnphi[2]
        push!(starts, [log(P), clamp(uideal, -600.0, 600.0)])
        push!(starts, [log(P), clamp(u0, -600.0, 600.0)])
    end
    for P in pressures[1:min(length(pressures), 5)]
        for u in (-4.0, 0.0, 4.0)
            push!(starts, [log(P), u])
        end
    end

    tried = Vector{Float64}[]
    for start in starts
        any(q -> maximum(abs, start .- q) < 1.0e-7, tried) && continue
        push!(tried, start)
        solution = _bubble_newton(start, evaluate)
        if solution !== nothing &&
           _separate_phases(solution.liquid, solution.vapor) &&
           maximum(abs, solution.F) <= BUBBLE_TOL
            return _bubble_result(solution)
        end
    end
    return _bubble_failure("no distinct-phase bubble solution converged from the starting set")
end