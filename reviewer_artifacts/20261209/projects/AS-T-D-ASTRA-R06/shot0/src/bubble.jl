function _single_component(model, i)
    return _Parameters([model.m[i]], [model.sigma[i]],
                       [model.epsilon[i]], zeros(1, 1))
end

function _coexistence_at_pressure(iso, pressure)
    roots = _density_roots(iso, pressure)
    length(roots) >= 2 || return nothing
    ev = first(roots)
    el = last(roots)
    log(el / ev) > 1.0e-5 || return nothing
    vapor = _eta_eos(iso.th, ev)
    liquid = _eta_eos(iso.th, el)
    gv = vapor.a + vapor.Z - 1.0 - log(vapor.Z)
    gl = liquid.a + liquid.Z - 1.0 - log(liquid.Z)
    return (delta=gl - gv, etaL=el, etaV=ev)
end

function _saturation_result(iso, pressure, value)
    scale = _packing_scale(iso.th)
    return (
        P=pressure,
        rhoL=value.etaL * scale,
        rhoV=value.etaV * scale,
        residual=abs(value.delta)
    )
end

function _refine_saturation(iso, lower, upper, vlower, vupper)
    if abs(vlower.delta) <= 2.0e-10
        return _saturation_result(iso, lower, vlower)
    end
    if abs(vupper.delta) <= 2.0e-10
        return _saturation_result(iso, upper, vupper)
    end
    signbit(vlower.delta) != signbit(vupper.delta) || return nothing
    ll = log(lower)
    lu = log(upper)
    fl = vlower.delta
    best = nothing
    besterror = Inf
    for iteration in 1:100
        lp = 0.5 * (ll + lu)
        pressure = exp(lp)
        value = _coexistence_at_pressure(iso, pressure)
        value === nothing && return nothing
        if abs(value.delta) < besterror
            best = _saturation_result(iso, pressure, value)
            besterror = abs(value.delta)
        end
        abs(value.delta) <= 2.0e-10 && return best
        if signbit(value.delta) == signbit(fl)
            ll = lp
            fl = value.delta
        else
            lu = lp
        end
        lu - ll <= 2.0e-13 && break
    end
    return besterror <= 2.0e-8 ? best : nothing
end

# Pure saturation is also used to generate parameter-dependent binary seeds.
function _pure_saturation(T, model)
    iso = _isotherm(T, [1.0], model)
    length(iso.knots) >= 4 || return nothing

    high = iso.pscale * _eta_eos(iso.th, iso.knots[2]).p
    low = max(0.0, iso.pscale * _eta_eos(iso.th, iso.knots[end - 1]).p)
    (isfinite(high) && high > low && high > 0.0) || return nothing
    width = high - low
    lower = low > 0.0 ? low + 1.0e-10 * width : high * 1.0e-14
    upper = high - 1.0e-10 * width
    lower < upper || return nothing

    vl = _coexistence_at_pressure(iso, lower)
    vu = _coexistence_at_pressure(iso, upper)
    if vl !== nothing && vu !== nothing
        answer = _refine_saturation(iso, lower, upper, vl, vu)
        answer !== nothing && return answer
    end

    grid = sort!(unique(vcat(
        exp.(collect(range(log(lower), log(upper); length=65))),
        collect(range(lower, upper; length=33))
    )))
    previous_pressure = NaN
    previous_value = nothing
    for pressure in grid
        value = _coexistence_at_pressure(iso, pressure)
        value === nothing && continue
        abs(value.delta) <= 2.0e-10 &&
            return _saturation_result(iso, pressure, value)
        if previous_value !== nothing
            answer = _refine_saturation(
                iso, previous_pressure, pressure, previous_value, value)
            answer !== nothing && return answer
        end
        previous_pressure = pressure
        previous_value = value
    end
    return nothing
end

# Both fractions are evaluated independently to retain small trace fractions.
function _binary_fractions(w)
    if w >= 0.0
        t = exp(-w)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(w)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

_softplus(v) = max(v, 0.0) + log1p(exp(-abs(v)))

function _bubble_evaluation(z, T, x, thL, model)
    all(isfinite, z) || return nothing
    (-700.0 < z[1] < log(ETA_MAX) &&
     -700.0 < z[2] < log(ETA_MAX) &&
     abs(z[3]) < 700.0) || return nothing

    etaL = exp(z[1])
    etaV = exp(z[2])
    y = _binary_fractions(z[3])
    thV = _thermal(T, y, model)
    rhoL = etaL * _packing_scale(thL)
    rhoV = etaV * _packing_scale(thV)
    (rhoL > 0.0 && rhoV > 0.0 && log(rhoL / rhoV) > 1.0e-5) ||
        return nothing

    try
        liquid = _properties(T, rhoL, x, model)
        vapor = _properties(T, rhoV, y, model)
        (liquid.P_Pa > 0.0 && vapor.P_Pa > 0.0 &&
         liquid.dPdrho_molar > 0.0 && vapor.dPdrho_molar > 0.0) ||
            return nothing

        logy = [-_softplus(-z[3]), -_softplus(z[3])]
        # At fixed T, species ideal chemical potentials differ between phases
        # by log(rho*x). Species-dependent reference constants cancel.
        F = [
            log(liquid.P_Pa) - log(vapor.P_Pa),
            log(rhoL) + log(x[1]) + liquid.mu_res_over_RT[1] -
                log(rhoV) - logy[1] - vapor.mu_res_over_RT[1],
            log(rhoL) + log(x[2]) + liquid.mu_res_over_RT[2] -
                log(rhoV) - logy[2] - vapor.mu_res_over_RT[2]
        ]
        all(isfinite, F) || return nothing
        return (F=F, liquid=liquid, vapor=vapor, y=y)
    catch err
        if err isa _CalculationError || err isa DomainError
            return nothing
        end
        rethrow()
    end
end

function _bubble_jacobian(z, current, T, x, thL, model)
    J = zeros(3, 3)
    for j in 1:3
        h = 1.0e-5 * max(1.0, abs(z[j]))
        found = false
        for attempt in 1:9
            plus = copy(z)
            minus = copy(z)
            plus[j] += h
            minus[j] -= h
            vp = _bubble_evaluation(plus, T, x, thL, model)
            vm = _bubble_evaluation(minus, T, x, thL, model)
            if vp !== nothing && vm !== nothing
                J[:, j] = (vp.F - vm.F) / (2.0 * h)
                found = true
                break
            elseif vp !== nothing
                J[:, j] = (vp.F - current.F) / h
                found = true
                break
            elseif vm !== nothing
                J[:, j] = (current.F - vm.F) / h
                found = true
                break
            end
            h *= 0.25
        end
        found || return nothing
    end
    return all(isfinite, J) ? J : nothing
end

function _bubble_newton(z0, T, x, thL, model)
    z = copy(z0)
    current = _bubble_evaluation(z, T, x, thL, model)
    current === nothing && return nothing
    for iteration in 1:100
        residual = maximum(abs.(current.F))
        if residual <= 3.0e-9
            return (value=current, iterations=iteration, residual=residual)
        end
        J = _bubble_jacobian(z, current, T, x, thL, model)
        J === nothing && return nothing
        accepted = false
        merit = sum(abs2, current.F)

        for regularization in (0.0, 1.0e-6, 1.0e-3, 0.1, 10.0)
            step = try
                if regularization == 0.0
                    -(J \ current.F)
                else
                    -((transpose(J) * J + regularization * I) \
                      (transpose(J) * current.F))
                end
            catch err
                if err isa SingularException || err isa PosDefException
                    continue
                end
                rethrow()
            end
            all(isfinite, step) || continue
            limiter = max(1.0, abs(step[1]), abs(step[2]) / 2.0,
                          abs(step[3]) / 3.0)
            step ./= limiter
            damping = 1.0
            for backtrack in 1:24
                trialz = z + damping * step
                trial = _bubble_evaluation(trialz, T, x, thL, model)
                if trial !== nothing &&
                   sum(abs2, trial.F) < merit * (1.0 - 1.0e-4 * damping)
                    z = trialz
                    current = trial
                    accepted = true
                    break
                end
                damping *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _verify_bubble(candidate, T, x, isoL, model)
    value = candidate.value
    pressure = 0.5 * (value.liquid.P_Pa + value.vapor.P_Pa)
    y = value.y ./ sum(value.y)
    isoV = _isotherm(T, y, model)
    rootsL = _density_roots(isoL, pressure)
    rootsV = _density_roots(isoV, pressure)
    (isempty(rootsL) || isempty(rootsV)) && return nothing
    rhoL = last(rootsL) * _packing_scale(isoL.th)
    rhoV = first(rootsV) * _packing_scale(isoV.th)
    log(rhoL / rhoV) > 1.0e-5 || return nothing
    (isapprox(rhoL, value.liquid.rho_mol_m3; rtol=5.0e-6) &&
     isapprox(rhoV, value.vapor.rho_mol_m3; rtol=5.0e-6)) ||
        return nothing

    liquid = _properties(T, rhoL, x, model)
    vapor = _properties(T, rhoV, y, model)
    equality = log.(x) + liquid.lnphi - log.(y) - vapor.lnphi
    pressure_error = max(abs(liquid.P_Pa / pressure - 1.0),
                         abs(vapor.P_Pa / pressure - 1.0))
    residual = max(maximum(abs.(equality)), pressure_error)
    residual <= 5.0e-8 || return nothing
    return (
        P_Pa=pressure,
        y_vapor=y,
        rho_liquid_mol_m3=rhoL,
        rho_vapor_mol_m3=rhoV,
        converged=true,
        residual=residual,
        iterations=candidate.iterations
    )
end

function _failed_bubble(n, reason)
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message=reason
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point. Pressure is returned in Pa and
phase densities in mol/m³. Pure-component endpoints are handled using
pure saturation; a one-component input is also accepted.

A successful result requires distinct mechanically stable liquid and vapor
states, pressure closure, and component fugacity equality. No critical
constants, component identities, or external property tables are used.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    model = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    x = _composition(x_liquid, n)
    _masses(molar_mass_g_mol, n)

    try
        if n == 1 || any(iszero, x)
            active = argmax(x)
            sat = _pure_saturation(T, _single_component(model, active))
            sat === nothing &&
                return _failed_bubble(n, "no distinct pure saturation phases found")
            return (
                P_Pa=sat.P,
                y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhoL,
                rho_vapor_mol_m3=sat.rhoV,
                converged=true,
                residual=sat.residual
            )
        end

        isoL = _isotherm(T, x, model)
        sats = [_pure_saturation(T, _single_component(model, i)) for i in 1:2]
        pressure_seeds = Float64[]
        raoult_w = nothing
        if all(s -> s !== nothing, sats)
            p0 = x[1] * sats[1].P + x[2] * sats[2].P
            push!(pressure_seeds, p0)
            raoult_w = log(x[1] * sats[1].P) - log(x[2] * sats[2].P)
        end
        for sat in sats
            if sat !== nothing
                append!(pressure_seeds, [sat.P, 0.3 * sat.P, 3.0 * sat.P])
            end
        end
        append!(pressure_seeds, isoL.pscale .* [
            1.0e-6, 1.0e-5, 1.0e-4, 1.0e-3,
            0.003, 0.01, 0.03, 0.1, 0.3
        ])
        pressure_seeds = unique(filter(p -> isfinite(p) && p > 0.0, pressure_seeds))
        attempts = 0

        for pressure in pressure_seeds
            rootsL = _density_roots(isoL, pressure)
            isempty(rootsL) && continue
            etaL = last(rootsL)
            rhoL = etaL * _packing_scale(isoL.th)
            liquid = _properties(T, rhoL, x, model)
            liquid.dPdrho_molar > 0.0 || continue

            # Ideal-vapor estimate using the actual liquid fugacity.
            w_estimate = log(x[1]) + liquid.lnphi[1] -
                         log(x[2]) - liquid.lnphi[2]
            w_seeds = [clamp(w_estimate, -690.0, 690.0)]
            if raoult_w !== nothing
                push!(w_seeds, clamp(raoult_w, -690.0, 690.0))
            end
            append!(w_seeds, [
                log(x[1]) - log(x[2]),
                log(0.05 / 0.95), 0.0, log(0.95 / 0.05)
            ])

            for w in unique(w_seeds)
                y = _binary_fractions(w)
                isoV = _isotherm(T, y, model)
                rootsV = _density_roots(isoV, pressure)
                isempty(rootsV) && continue
                etaV = first(rootsV)
                rhoV = etaV * _packing_scale(isoV.th)
                log(rhoL / rhoV) > 1.0e-5 || continue
                attempts += 1
                candidate = _bubble_newton(
                    [log(etaL), log(etaV), w], T, x, isoL.th, model)
                if candidate !== nothing
                    verified = _verify_bubble(candidate, T, x, isoL, model)
                    verified !== nothing && return verified
                end
                attempts >= 140 &&
                    return _failed_bubble(n, "bubble iteration exhausted its starting states")
            end
        end
        return _failed_bubble(n, "no distinct bubble equilibrium converged")
    catch err
        if err isa _CalculationError
            return _failed_bubble(n, err.message)
        end
        rethrow()
    end
end