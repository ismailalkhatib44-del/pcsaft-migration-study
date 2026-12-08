function _bubble_failure(reason)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, residual_norm=Inf, iterations=0, reason=reason,
    )
end

function _bubble_success(P, y, rhoL, rhoV, residual, iterations)
    return (
        P_Pa=P, y_vapor=copy(y),
        rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
        converged=true, residual_norm=residual, iterations=iterations,
        reason="",
    )
end

function _sat_evaluation(c, turns, logP)
    P = exp(logP)
    roots = _density_roots(c, P, turns)
    length(roots) >= 2 || return nothing
    etaV = first(roots)
    etaL = last(roots)
    rhoV = etaV / c.factor
    rhoL = etaL / c.factor
    rhoL > 1.00001 * rhoV || return nothing
    ZL = _z(c, etaL)
    ZV = _z(c, etaV)
    ZL > 0.0 && ZV > 0.0 || return nothing
    lphiL = _a(c, etaL) + ZL - 1.0 - log(ZL)
    lphiV = _a(c, etaV) + ZV - 1.0 - log(ZV)
    residual = lphiL - lphiV
    isfinite(residual) || return nothing
    return (P=P, rhoL=rhoL, rhoV=rhoV, residual=residual)
end

# Pure-component saturation also handles the binary composition endpoints.
function _saturation(T, p)
    c = _context(T, [1.0], p)
    turns = _spinodals(c)
    length(turns) >= 2 ||
        return _bubble_failure("no separated vapor and liquid branches at this temperature")
    pressure_scale = R * T / c.factor
    lower_pressure = max(0.0, pressure_scale * _q(c, last(turns)))
    upper_pressure = pressure_scale * _q(c, first(turns))
    isfinite(upper_pressure) && upper_pressure > lower_pressure &&
        upper_pressure > 0.0 ||
        return _bubble_failure("no positive-pressure coexistence interval")

    lower = max(upper_pressure * 1.0e-10, lower_pressure * (1.0 + 1.0e-8))
    upper = upper_pressure * (1.0 - 1.0e-8)
    lower < upper ||
        return _bubble_failure("coexistence interval is numerically unresolved")

    previous = nothing
    previous_logP = NaN
    for logP in range(log(lower), log(upper); length=97)
        current = _sat_evaluation(c, turns, logP)
        current === nothing && continue
        if abs(current.residual) <= 2.0e-9
            return _bubble_success(
                current.P, [1.0], current.rhoL, current.rhoV,
                abs(current.residual), 0,
            )
        end
        if previous !== nothing &&
           signbit(current.residual) != signbit(previous.residual)
            lo = previous_logP
            hi = logP
            flo = previous.residual
            for iteration in 1:90
                mid = lo + 0.5 * (hi - lo)
                trial = _sat_evaluation(c, turns, mid)
                trial === nothing &&
                    return _bubble_failure("saturation density solve failed inside bracket")
                if abs(trial.residual) <= 2.0e-9
                    return _bubble_success(
                        trial.P, [1.0], trial.rhoL, trial.rhoV,
                        abs(trial.residual), iteration,
                    )
                end
                if signbit(trial.residual) == signbit(flo)
                    lo = mid
                    flo = trial.residual
                else
                    hi = mid
                end
                hi - lo <= 1.0e-13 && break
            end
            return _bubble_failure("saturation fugacity residual did not converge")
        end
        previous = current
        previous_logP = logP
    end
    return _bubble_failure("could not bracket a nontrivial saturation solution")
end

# Stable logistic evaluation preserves a positive minority fraction.
function _vapor_composition(u)
    if u >= 0.0
        e = exp(-u)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(u)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_evaluation(logP, u, T, x, p, cL, turnsL)
    isfinite(logP) && isfinite(u) && -690.0 < logP < 690.0 &&
        abs(u) < 690.0 || return nothing
    P = exp(logP)
    y = _vapor_composition(u)
    rootsL = _density_roots(cL, P, turnsL)
    isempty(rootsL) && return nothing
    etaL = last(rootsL)
    if length(turnsL) >= 2 && etaL <= last(turnsL)
        return nothing
    end

    cV = _context(T, y, p)
    turnsV = _spinodals(cV)
    rootsV = _density_roots(cV, P, turnsV)
    isempty(rootsV) && return nothing
    etaV = first(rootsV)
    if length(turnsV) >= 2 && etaV >= first(turnsV)
        return nothing
    end

    rhoL = etaL / cL.factor
    rhoV = etaV / cV.factor
    # Exclude the homogeneous solution y=x, rhoL=rhoV.
    rhoL > 1.000001 * rhoV || return nothing
    chemL = _chemical(cL, etaL)
    chemV = _chemical(cV, etaV)
    F = [
        log(x[i]) + chemL.lnphi[i] - log(y[i]) - chemV.lnphi[i]
        for i in 1:2
    ]
    all(isfinite, F) || return nothing
    return (P=P, y=y, rhoL=rhoL, rhoV=rhoV, F=F)
end

_norm2(F) = max(abs(F[1]), abs(F[2]))

function _bubble_column(current, plus, minus, h)
    if plus !== nothing && minus !== nothing
        return (
            (plus.F[1] - minus.F[1]) / (2.0 * h),
            (plus.F[2] - minus.F[2]) / (2.0 * h),
        )
    elseif plus !== nothing
        return (
            (plus.F[1] - current.F[1]) / h,
            (plus.F[2] - current.F[2]) / h,
        )
    elseif minus !== nothing
        return (
            (current.F[1] - minus.F[1]) / h,
            (current.F[2] - minus.F[2]) / h,
        )
    end
    return nothing
end

function _bubble_newton(logP, u, T, x, p, cL, turnsL)
    evaluate = (lp, v) -> _bubble_evaluation(lp, v, T, x, p, cL, turnsL)
    current = evaluate(logP, u)
    current === nothing && return nothing

    for iteration in 1:70
        residual = _norm2(current.F)
        if residual <= 2.0e-9
            # Extremely near-critical states cannot reliably be distinguished
            # from the trivial homogeneous solution by this solver.
            current.rhoL > 1.001 * current.rhoV || return nothing
            return _bubble_success(
                current.P, current.y, current.rhoL, current.rhoV,
                residual, iteration,
            )
        end

        h = 2.0e-4
        colP = _bubble_column(
            current, evaluate(logP + h, u), evaluate(logP - h, u), h,
        )
        colU = _bubble_column(
            current, evaluate(logP, u + h), evaluate(logP, u - h), h,
        )
        (colP === nothing || colU === nothing) && return nothing
        a, c = colP
        b, d = colU
        determinant = a * d - b * c
        isfinite(determinant) && abs(determinant) > 1.0e-14 ||
            return nothing

        dp = (-d * current.F[1] + b * current.F[2]) / determinant
        du = (c * current.F[1] - a * current.F[2]) / determinant
        all(isfinite, (dp, du)) || return nothing
        scale = max(1.0, abs(dp) / 2.0, abs(du) / 3.0)
        dp /= scale
        du /= scale

        accepted = false
        damping = 1.0
        for line_iteration in 1:18
            trial = evaluate(logP + damping * dp, u + damping * du)
            if trial !== nothing &&
               _norm2(trial.F) < (1.0 - 1.0e-4 * damping) * residual
                logP += damping * dp
                u += damping * du
                current = trial
                accepted = true
                break
            end
            damping *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _add_seed!(seeds, logP, u)
    isfinite(logP) && isfinite(u) &&
        -680.0 < logP < 680.0 && abs(u) < 680.0 || return
    for seed in seeds
        if abs(seed[1] - logP) < 0.04 && abs(seed[2] - u) < 0.04
            return
        end
    end
    push!(seeds, (Float64(logP), Float64(u)))
    return
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary bubble point from equality of component
fugacities. Pressure and both phase densities are calculated from the EOS.
No saturation-pressure tables or component-name heuristics are used.
Failure, including unresolved critical coalescence, returns converged=false.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij,
)
    T = _positive(T_K, "T_K")
    x, p = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _masses(molar_mass_g_mol, 2)

    identical = p.m[1] == p.m[2] &&
                p.sigma[1] == p.sigma[2] &&
                p.epsilon[1] == p.epsilon[2] &&
                p.kij[1, 2] == 0.0
    if x[1] == 0.0 || x[2] == 0.0 || identical
        active = x[1] == 0.0 ? 2 : 1
        result = _saturation(T, _pure_parameters(p, active))
        result.converged || return _bubble_failure(result.reason)
        return _bubble_success(
            result.P_Pa, x, result.rho_liquid_mol_m3,
            result.rho_vapor_mol_m3, result.residual_norm, result.iterations,
        )
    end

    cL = _context(T, x, p)
    turnsL = _spinodals(cL)
    pressure_scale = R * T / cL.factor
    isfinite(pressure_scale) && pressure_scale > 0.0 ||
        return _bubble_failure("invalid numerical pressure scale")

    # Liquid fugacities supply parameterized initial pressure/composition
    # estimates. Several pressure levels cover metastable liquid branches
    # whose lower spinodal pressure is positive.
    seeds = Tuple{Float64, Float64}[]
    for fraction in (1.0e-6, 1.0e-4, 0.001, 0.005, 0.02, 0.06, 0.15, 0.4, 1.0)
        probeP = pressure_scale * fraction
        rootsL = _density_roots(cL, probeP, turnsL)
        isempty(rootsL) && continue
        etaL = last(rootsL)
        if length(turnsL) >= 2 && etaL <= last(turnsL)
            continue
        end
        chemL = _chemical(cL, etaL)
        logweights = [
            log(x[i]) + chemL.lnphi[i] + log(probeP) for i in 1:2
        ]
        all(isfinite, logweights) || continue
        largest = max(logweights[1], logweights[2])
        estimate_logP = largest +
            log(exp(logweights[1] - largest) + exp(logweights[2] - largest))
        estimate_u = logweights[1] - logweights[2]
        for multiplier in (0.4, 0.8, 1.0, 1.3)
            _add_seed!(seeds, estimate_logP + log(multiplier), estimate_u)
        end
        _add_seed!(seeds, log(probeP), estimate_u)
    end

    for (logP, u) in seeds
        result = _bubble_newton(logP, u, T, x, p, cL, turnsL)
        result !== nothing && return result
    end

    return _bubble_failure(
        "no separated bubble point converged; coexistence may be absent or numerically unresolved",
    )
end