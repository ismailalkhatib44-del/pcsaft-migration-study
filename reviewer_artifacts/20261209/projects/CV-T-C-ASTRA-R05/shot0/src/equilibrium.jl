function _failed_bubble(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

_softplus(s) = s > 0 ? s + log1p(exp(-s)) : log1p(exp(s))

function _vapor_composition(s)
    logs = [-_softplus(-s), -_softplus(s)]
    return exp.(logs), logs
end

# Saturation for a pure component, including a binary composition endpoint.
# The fugacity difference is evaluated between distinct density branches.
function _pure_saturation(iso, intervals)
    length(intervals) >= 2 || return nothing
    vlo, vhi = first(intervals)
    llo, lhi = last(intervals)
    lower = max(0.0, _pressure(iso, vlo), _pressure(iso, llo))
    upper = min(_pressure(iso, vhi), _pressure(iso, lhi))
    isfinite(lower) && isfinite(upper) && upper > lower && upper > 0 ||
        return nothing

    span = upper - lower
    pmin = max(lower + 1.0e-10 * span, upper * 1.0e-13, 1.0e-12)
    pmax = upper - 1.0e-10 * span
    pmin < pmax || return nothing

    function difference(logp)
        p = exp(logp)
        roots = _density_roots(iso, p, intervals)
        length(roots) >= 2 || return nothing
        ev, el = first(roots), last(roots)
        el / ev > 1.001 || return nothing
        value = _gibbs_reduced(iso, el) - _gibbs_reduced(iso, ev)
        return (value=value, P=p, etaL=el, etaV=ev)
    end

    previous = nothing
    previous_logp = NaN
    left = NaN
    right = NaN
    fl = NaN
    for logp in range(log(pmin), log(pmax); length=100)
        current = difference(logp)
        current === nothing && continue
        if abs(current.value) < 1.0e-11
            return current
        end
        if previous !== nothing && signbit(previous.value) != signbit(current.value)
            left, right, fl = previous_logp, logp, previous.value
            break
        end
        previous, previous_logp = current, logp
    end
    isfinite(left) || return nothing

    for iteration in 1:100
        middle = (left + right) / 2
        current = difference(middle)
        current === nothing && return nothing
        if abs(current.value) < 1.0e-11 || right - left < 1.0e-12
            return current
        end
        if signbit(current.value) == signbit(fl)
            left, fl = middle, current.value
        else
            right = middle
        end
    end
    return nothing
end

# Unknowns are log(etaL), log(etaV), log(y1/y2).
# Chemical-potential equality uses ln(rho*x) + mu_res/(RT), avoiding
# logarithms of pressures during intermediate, possibly tensile iterates.
function _bubble_residual(T, x, model, isoL, u)
    all(isfinite, u) || return nothing
    -60 < u[1] < log(ETA_MAX) || return nothing
    -60 < u[2] < log(ETA_MAX) || return nothing
    abs(u[3]) < 600 || return nothing
    etaL, etaV = exp(u[1]), exp(u[2])
    y, logy = _vapor_composition(u[3])
    isoV = _prepare(T, y, model)
    rhoL = etaL / isoL.eta_per_rho
    rhoV = etaV / isoV.eta_per_rho
    rhoL > rhoV * (1 + 1.0e-8) || return nothing

    qL = _at_eta(isoL, etaL)
    qV = _at_eta(isoV, etaV)
    muL = _chemical_potential(T, rhoL, x, model, isoL)
    muV = _chemical_potential(T, rhoV, y, model, isoV)
    ratio = rhoV / rhoL
    residual = [
        (qL.Z - ratio * qV.Z) / sqrt(ratio),
        -log(ratio) + log(x[1]) - logy[1] + muL[1] - muV[1],
        -log(ratio) + log(x[2]) - logy[2] + muL[2] - muV[2]
    ]
    all(isfinite, residual) || return nothing
    return (residual=residual, etaL=etaL, etaV=etaV, y=y,
            rhoL=rhoL, rhoV=rhoV, isoV=isoV,
            pL=rhoL * R * T * qL.Z,
            pV=rhoV * R * T * qV.Z)
end

function _bubble_jacobian(T, x, model, isoL, u, current)
    jacobian = zeros(3, 3)
    h = 1.0e-5
    for j in 1:3
        plus, minus = copy(u), copy(u)
        plus[j] += h
        minus[j] -= h
        rp = _bubble_residual(T, x, model, isoL, plus)
        rm = _bubble_residual(T, x, model, isoL, minus)
        if rp !== nothing && rm !== nothing
            jacobian[:, j] = (rp.residual - rm.residual) / (2 * h)
        elseif rp !== nothing
            jacobian[:, j] = (rp.residual - current.residual) / h
        elseif rm !== nothing
            jacobian[:, j] = (current.residual - rm.residual) / h
        else
            return nothing
        end
    end
    return all(isfinite, jacobian) ? jacobian : nothing
end

function _linear_step(matrix, rhs)
    try
        result = matrix \ rhs
        return all(isfinite, result) ? result : nothing
    catch err
        if err isa SingularException || err isa PosDefException ||
           err isa LAPACKException
            return nothing
        end
        rethrow()
    end
end

function _bubble_newton(T, x, model, isoL, initial)
    u = copy(initial)
    current = _bubble_residual(T, x, model, isoL, u)
    current === nothing && return nothing
    for iteration in 1:90
        r = current.residual
        maximum(abs.(r)) < 2.0e-10 && return current
        jacobian = _bubble_jacobian(T, x, model, isoL, u, current)
        jacobian === nothing && return nothing
        old_norm = norm(r)
        accepted = false

        # Newton first; regularized least-squares directions provide a
        # fallback when the Newton direction reaches an inadmissible region.
        for damping in (0.0, 1.0e-5, 1.0e-3, 0.1, 10.0)
            step = if damping == 0
                _linear_step(jacobian, -r)
            else
                _linear_step(jacobian' * jacobian + damping * I,
                             -(jacobian' * r))
            end
            step === nothing && continue
            largest = maximum(abs.(step))
            largest > 2 && (step .*= 2 / largest)
            scale = 1.0
            for line_iteration in 1:22
                trial_u = u + scale * step
                trial = _bubble_residual(T, x, model, isoL, trial_u)
                if trial !== nothing &&
                   norm(trial.residual) < old_norm * (1 - 1.0e-4 * scale)
                    u, current = trial_u, trial
                    accepted = true
                    break
                end
                scale *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

# Re-solve both pressure equations on their requested outer stable branches.
# This rejects unstable stationary solutions and equal-phase Newton roots.
function _verify_bubble(T, x, model, isoL, intervalsL, candidate)
    P = (candidate.pL + candidate.pV) / 2
    isfinite(P) && P > 0 || return nothing
    abs(candidate.pL - candidate.pV) <= max(1.0e-4, 1.0e-7 * P) ||
        return nothing
    y = candidate.y ./ sum(candidate.y)
    isoV = _prepare(T, y, model)
    intervalsV = _stable_intervals(isoV)
    rootsL = _density_roots(isoL, P, intervalsL)
    rootsV = _density_roots(isoV, P, intervalsV)
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing
    etaL, etaV = last(rootsL), first(rootsV)
    rhoL = etaL / isoL.eta_per_rho
    rhoV = etaV / isoV.eta_per_rho

    rhoL / rhoV > 1.001 || return nothing
    abs(log(rhoL / candidate.rhoL)) < 1.0e-5 || return nothing
    abs(log(rhoV / candidate.rhoV)) < 1.0e-5 || return nothing
    _pressure_slope(isoL, etaL) > 0 || return nothing
    _pressure_slope(isoV, etaV) > 0 || return nothing

    qL, qV = _at_eta(isoL, etaL), _at_eta(isoV, etaV)
    muL = _chemical_potential(T, rhoL, x, model, isoL)
    muV = _chemical_potential(T, rhoV, y, model, isoV)
    lnphiL = muL .- log(qL.Z)
    lnphiV = muV .- log(qV.Z)
    residual = log.(x) + lnphiL - log.(y) - lnphiV
    maximum(abs.(residual)) < 1.0e-7 || return nothing
    abs(_pressure(isoL, etaL) - P) <= max(2.0e-5, 1.0e-8 * P) ||
        return nothing
    abs(_pressure(isoV, etaV) - P) <= max(2.0e-5, 1.0e-8 * P) ||
        return nothing

    return (P_Pa=P, y_vapor=y,
            rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
            lnphi_liquid=lnphiL, lnphi_vapor=lnphiV,
            log_fugacity_residual=residual,
            converged=true, message="Distinct stable liquid and vapor roots verified.")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point from equality of component fugacities
and phase pressures. All component parameters are explicit. Pure composition
endpoints are supported. Returns converged=false if distinct mechanically
stable phases cannot be verified; this is not a proof of absence of VLE.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, model = _parameters(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(DimensionMismatch("bubble_point requires exactly two components."))
    _masses(molar_mass_g_mol, 2)
    isoL = _prepare(T, x, model)
    intervalsL = _stable_intervals(isoL)

    if any(iszero, x)
        saturation = _pure_saturation(isoL, intervalsL)
        saturation === nothing &&
            return _failed_bubble("No distinct pure-component saturation roots found.")
        rhoL = saturation.etaL / isoL.eta_per_rho
        rhoV = saturation.etaV / isoL.eta_per_rho
        P = saturation.P
        ok = abs(_pressure(isoL, saturation.etaL) - P) <= max(2e-5, 1e-8 * P) &&
             abs(_pressure(isoL, saturation.etaV) - P) <= max(2e-5, 1e-8 * P)
        return (P_Pa=P, y_vapor=copy(x),
                rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
                converged=ok,
                message=ok ? "Pure-composition saturation endpoint converged." :
                             "Saturation pressure verification failed.")
    end

    liquid_seeds = Float64[]
    smallP = max(1.0e-3, R * T / isoL.eta_per_rho * 1.0e-8)
    initial_roots = _density_roots(isoL, smallP, intervalsL)
    if !isempty(initial_roots) && last(initial_roots) > 0.08
        push!(liquid_seeds, last(initial_roots))
    end
    if !isempty(intervalsL)
        lo, hi = last(intervalsL)
        if lo > 0
            push!(liquid_seeds, lo + 0.2 * (hi - lo))
        end
    end
    append!(liquid_seeds, [0.4, 0.5, 0.3, 0.6, 0.2])
    unique!(liquid_seeds)

    # At each candidate liquid density, its chemical potentials give an
    # ideal-vapor estimate for component partial densities. No named-fluid
    # correlation, critical-property table, or public case identification
    # enters the initialization.
    for etaL in liquid_seeds
        rhoL = etaL / isoL.eta_per_rho
        muL = _chemical_potential(T, rhoL, x, model, isoL)
        logs = log.(rhoL .* x) + muL
        all(isfinite, logs) || continue
        s0 = clamp(logs[1] - logs[2], -100.0, 100.0)
        lognv = max(logs[1], logs[2]) +
                log1p(exp(-abs(logs[1] - logs[2])))

        for composition_shift in (0.0, -2.0, 2.0)
            s = s0 + composition_shift
            y, unused_logs = _vapor_composition(s)
            isoV = _prepare(T, y, model)
            for density_factor in (1.0, 0.25, 3.0)
                nv = exp(clamp(lognv + log(density_factor), -40.0, log(rhoL * 0.65)))
                etaV = clamp(nv * isoV.eta_per_rho, 1.0e-14, 0.2)
                etaV = min(etaV, 0.65 * rhoL * isoV.eta_per_rho)
                etaV > 0 || continue
                seed = [log(etaL), log(etaV), s]
                candidate = _bubble_newton(T, x, model, isoL, seed)
                candidate === nothing && continue
                result = _verify_bubble(T, x, model, isoL, intervalsL, candidate)
                result !== nothing && return result
            end
        end
    end
    return _failed_bubble("Bubble search did not verify distinct stable phases.")
end