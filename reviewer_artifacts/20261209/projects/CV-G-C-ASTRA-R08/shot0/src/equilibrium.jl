function _pure_model(model, i)
    return Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1))
end

# Equality of total chemical potential avoids subtracting logarithms of
# tiny liquid Z values at low saturation pressures.
function _saturation_trial(c, branches, logP)
    P = exp(logP)
    roots = _pressure_roots(c, branches, P)
    length(roots) >= 2 || return nothing
    etaV, etaL = first(roots), last(roots)
    v, l = _point(c, etaV), _point(c, etaL)
    l.rho > v.rho * (1 + 1e-6) || return nothing
    f = log(l.rho) - log(v.rho) + l.a + l.Z - v.a - v.Z
    return (f = f, P = P, etaL = etaL, etaV = etaV,
            rhoL = l.rho, rhoV = v.rho)
end

function _pure_saturation(T, model)
    c = _prepare(T, [1.0], model)
    branches = _branches(c)
    length(branches) >= 2 || return nothing

    vapor_branch = first(branches)
    liquid_branch = last(branches)
    pmin = max(0.0, _point(c, liquid_branch[1]).P,
               _point(c, vapor_branch[1]).P)
    pmax = min(_point(c, vapor_branch[2]).P,
               _point(c, liquid_branch[2]).P)
    isfinite(pmax) && pmax > pmin && pmax > 0 || return nothing

    high = pmax - (pmax - pmin) * 1e-8
    high > 0 || return nothing
    logs = if pmin > 0
        low = pmin + (pmax - pmin) * 1e-8
        collect(range(log(high), log(low); length = 90))
    else
        # Wide lower bound is numerical, not a fluid-specific correlation.
        h = log(high)
        collect(range(h, max(h - 640.0, -680.0); length = 641))
    end

    previous = nothing
    previous_log = NaN
    for lp in logs
        trial = _saturation_trial(c, branches, lp)
        trial === nothing && continue
        if abs(trial.f) <= 2e-11
            return trial
        end
        if previous !== nothing && _signchange(previous.f, trial.f)
            objective(z) = begin
                t = _saturation_trial(c, branches, z)
                t === nothing ? NaN : t.f
            end
            root = _bisect(objective, min(lp, previous_log), max(lp, previous_log))
            solution = _saturation_trial(c, branches, root)
            if solution !== nothing && abs(solution.f) <= 2e-8
                return solution
            end
            return nothing
        end
        previous, previous_log = trial, lp
    end
    return nothing
end

function _fractions(logit)
    if logit >= 0
        q = exp(-logit)
        return [1 / (1 + q), q / (1 + q)]
    else
        q = exp(logit)
        return [q / (1 + q), 1 / (1 + q)]
    end
end

function _logit(y)
    z = clamp(y, 1e-14, 1 - 1e-14)
    return log(z) - log1p(-z)
end

# Unknowns are log(eta_liquid), log(eta_vapor), log(y1/y2).
# Residuals use total chemical potentials, allowing intermediate negative
# pressures without evaluating log(P) or log(Z).
function _bubble_residual(u, cl, model)
    all(isfinite, u) || return nothing
    -700 < u[1] < log(ETA_MAX) || return nothing
    -700 < u[2] < log(ETA_MAX) || return nothing
    abs(u[3]) < 700 || return nothing

    etaL, etaV = exp(u[1]), exp(u[2])
    y = _fractions(u[3])
    cv = _prepare(cl.T, y, model)
    rhoL, rhoV = etaL / cl.k3, etaV / cv.k3
    rhoL > rhoV * (1 + 1e-6) || return nothing

    l = _chemical(cl, etaL, model)
    v = _chemical(cv, etaV, model)
    ratio_log = log(rhoL) - log(rhoV)
    residual = [
        l.Z - (rhoV / rhoL) * v.Z,
        ratio_log + log(cl.x[1]) - log(y[1]) + l.mu[1] - v.mu[1],
        ratio_log + log(cl.x[2]) - log(y[2]) + l.mu[2] - v.mu[2],
    ]
    all(isfinite, residual) || return nothing
    return (
        residual = residual, L = l, V = v, y = y,
        etaL = etaL, etaV = etaV, cv = cv,
    )
end

function _bubble_newton(start, cl, model)
    u = copy(start)
    current = _bubble_residual(u, cl, model)
    current === nothing && return nothing

    for iteration in 1:90
        r = current.residual
        if maximum(abs, r) < 3e-10
            return current
        end
        merit = sum(abs2, r)
        J = Matrix{Float64}(undef, 3, 3)
        h = 1e-5
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            plus = _bubble_residual(up, cl, model)
            minus = _bubble_residual(um, cl, model)
            if plus !== nothing && minus !== nothing
                J[:, j] = (plus.residual - minus.residual) / (2 * h)
            elseif plus !== nothing
                J[:, j] = (plus.residual - r) / h
            elseif minus !== nothing
                J[:, j] = (r - minus.residual) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing

        accepted = false
        for damping in (0.0, 1e-6, 1e-3, 0.1, 10.0)
            direction = try
                if damping == 0
                    -(J \ r)
                else
                    H = transpose(J) * J
                    scale = max(maximum(abs, H), 1.0)
                    -((H + damping * scale * I) \ (transpose(J) * r))
                end
            catch
                continue
            end
            all(isfinite, direction) || continue
            cap = max(1.0, abs(direction[1]) / 0.35,
                      abs(direction[2]) / 2.0, abs(direction[3]) / 3.0)
            direction ./= cap

            step = 1.0
            for backtrack in 1:22
                candidate_u = u + step * direction
                candidate = _bubble_residual(candidate_u, cl, model)
                if candidate !== nothing &&
                   sum(abs2, candidate.residual) < merit * (1 - 1e-4 * step)
                    u, current = candidate_u, candidate
                    accepted = true
                    break
                end
                step /= 2
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

# Re-invert pressure on the specified outer density branches. This both
# rejects trivial/intermediate-root solutions and verifies final fugacities.
function _check_bubble(candidate, cl, liquid_branches, model)
    P = candidate.V.P
    isfinite(P) && P > 0 || return nothing
    candidate.L.dpdeta > 0 && candidate.V.dpdeta > 0 || return nothing

    liquid_roots = _pressure_roots(cl, liquid_branches, P)
    vapor_branches = _branches(candidate.cv)
    vapor_roots = _pressure_roots(candidate.cv, vapor_branches, P)
    isempty(liquid_roots) && return nothing
    isempty(vapor_roots) && return nothing
    etaL, etaV = last(liquid_roots), first(vapor_roots)
    abs(log(etaL / candidate.etaL)) < 2e-5 || return nothing
    abs(log(etaV / candidate.etaV)) < 2e-5 || return nothing

    l = _chemical(cl, etaL, model)
    v = _chemical(candidate.cv, etaV, model)
    l.rho > v.rho * (1 + 1e-5) || return nothing
    l.dpdeta > 0 && v.dpdeta > 0 || return nothing
    differences = [
        log(l.rho) - log(v.rho) + log(cl.x[i]) - log(candidate.y[i]) +
        l.mu[i] - v.mu[i] for i in 1:2
    ]
    maximum(abs, differences) <= 2e-7 || return nothing

    return (
        P_Pa = P,
        y_vapor = copy(candidate.y),
        rho_liquid_mol_m3 = l.rho,
        rho_vapor_mol_m3 = v.rho,
        fugacity_log_residual = differences,
        pressure_residual_Pa = l.P - v.P,
        converged = true,
    )
end

function _bubble_failure(x, message)
    return (
        P_Pa = NaN,
        y_vapor = copy(x),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false,
        message = message,
    )
end

# An EOS-derived initialization only; it does not enter equilibrium equations.
function _volatility_estimate(T, model)
    saturation = _pure_saturation(T, model)
    saturation !== nothing && return saturation.P
    c = _prepare(T, [1.0], model)
    q = _point(c, 0.08)
    logf = log(R * T * q.rho) + q.a + q.Z - 1
    return exp(clamp(logf, -600.0, 600.0))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid coexistence at the supplied liquid
composition. Pure-fluid and binary endpoint compositions are also supported.
Failure, including absence of a separated vapor-liquid solution, returns
converged=false. This operation is not a general multicomponent flash or LLE
stability calculation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    model, X = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(X))

    present = findall(z -> z > 0, X)
    if length(present) == 1
        i = only(present)
        saturation = _pure_saturation(T, _pure_model(model, i))
        saturation === nothing &&
            return _bubble_failure(X, "No separated pure-fluid saturation solution")
        return (
            P_Pa = saturation.P,
            y_vapor = copy(X),
            rho_liquid_mol_m3 = saturation.rhoL,
            rho_vapor_mol_m3 = saturation.rhoV,
            fugacity_log_residual = [saturation.f],
            converged = true,
        )
    end

    cl = _prepare(T, X, model)
    liquid_branches = _branches(cl)
    isempty(liquid_branches) &&
        return _bubble_failure(X, "No stable liquid density interval")

    estimates = [_volatility_estimate(T, _pure_model(model, i)) for i in 1:2]
    Pguess = sum(X .* estimates)
    yguess = X[1] * estimates[1] / Pguess
    pressures = Pguess .* [1.0, 0.25, 2.0, 0.05, 5.0]

    liquid_starts = [
        _pressure_roots(cl, liquid_branches, P) for P in pressures
    ]
    yseeds = unique([clamp(yguess, 1e-14, 1 - 1e-14),
                     X[1], 0.5, 0.99, 0.01, 0.9, 0.1, 1e-5, 1 - 1e-5])

    for y1 in yseeds
        y0 = [y1, 1 - y1]
        cv = _prepare(T, y0, model)
        vapor_branches = _branches(cv)
        for j in eachindex(pressures)
            isempty(liquid_starts[j]) && continue
            vapor_roots = _pressure_roots(cv, vapor_branches, pressures[j])
            isempty(vapor_roots) && continue
            start = [log(last(liquid_starts[j])),
                     log(first(vapor_roots)), _logit(y1)]
            candidate = _bubble_newton(start, cl, model)
            if candidate !== nothing
                checked = _check_bubble(candidate, cl, liquid_branches, model)
                checked !== nothing && return checked
            end
        end

        # Additional starts can cross negative-pressure regions during
        # iteration, which pressure-based initialization alone cannot do.
        for (etaL, etaV) in ((0.45, 0.01), (0.35, 0.001),
                             (0.55, 0.05), (0.25, 0.10))
            start = [log(etaL), log(etaV), _logit(y1)]
            candidate = _bubble_newton(start, cl, model)
            if candidate !== nothing
                checked = _check_bubble(candidate, cl, liquid_branches, model)
                checked !== nothing && return checked
            end
        end
    end

    return _bubble_failure(
        X, "No converged separated vapor-liquid solution from bounded multistart search"
    )
end