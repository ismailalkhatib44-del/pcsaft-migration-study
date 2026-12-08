function _logistic(z)
    if z >= 0.0
        return 1.0 / (1.0 + exp(-z))
    else
        v = exp(z)
        return v / (1.0 + v)
    end
end

_logit(z) = log(z) - log1p(-z)

function _bubble_values(u, T, x, m, sigma, epsilon, kij, ctxL)
    etaL = ETA_MAX * _logistic(u[1])
    etaV = ETA_MAX * _logistic(u[2])
    y1 = _logistic(u[3])
    y = [y1, 1.0 - y1]
    ctxV = _context(T, y, m, sigma, epsilon, kij)
    rhoL = etaL / ctxL.c3
    rhoV = etaV / ctxV.c3
    qL, muL = _chemical(T, rhoL, x, m, sigma, epsilon, kij, ctxL)
    qV, muV = _chemical(T, rhoV, y, m, sigma, epsilon, kij, ctxV)

    # Equality of pressure, scaled by the positive ideal vapor pressure, and
    # equality of total chemical potentials. The latter avoids log(Z) during
    # iterations that temporarily have a negative calculated pressure.
    F = [(rhoL * qL.Z - rhoV * qV.Z) / rhoV,
         log(rhoL) + log(x[1]) + muL[1] -
             log(rhoV) - log(y[1]) - muV[1],
         log(rhoL) + log(x[2]) + muL[2] -
             log(rhoV) - log(y[2]) - muV[2]]
    return (F=F, y=y, rhoL=rhoL, rhoV=rhoV,
            etaL=etaL, etaV=etaV, qL=qL, qV=qV, ctxV=ctxV)
end

function _bubble_newton(start, T, x, m, sigma, epsilon, kij, ctxL)
    u = copy(start)
    for iteration in 1:110
        v = _bubble_values(u, T, x, m, sigma, epsilon, kij, ctxL)
        all(isfinite, v.F) || return nothing
        nf = maximum(abs.(v.F))
        if nf < 2.0e-8
            return v
        end
        J = zeros(3, 3)
        for j in 1:3
            h = 1.0e-5
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            fp = _bubble_values(up, T, x, m, sigma, epsilon, kij, ctxL).F
            fm = _bubble_values(um, T, x, m, sigma, epsilon, kij, ctxL).F
            J[:, j] = (fp .- fm) ./ (2.0 * h)
        end
        all(isfinite, J) || return nothing
        step = try
            -(J \ v.F)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        magnitude = maximum(abs.(step))
        if magnitude > 6.0
            step .*= 6.0 / magnitude
        end
        accepted = false
        damping = 1.0
        for backtrack in 1:24
            trial = clamp.(u .+ damping .* step, -90.0, 32.0)
            w = _bubble_values(trial, T, x, m, sigma, epsilon, kij, ctxL)
            if all(isfinite, w.F) &&
               w.rhoL > w.rhoV * (1.0 + 1.0e-5) &&
               maximum(abs.(w.F)) < nf * (1.0 - 1.0e-4 * damping)
                u = trial
                accepted = true
                break
            end
            damping *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _verify_bubble(v, T, x, m, sigma, epsilon, kij, ctxL, spinsL)
    PL = v.rhoL * R * T * v.qL.Z
    PV = v.rhoV * R * T * v.qV.Z
    isfinite(PL) && isfinite(PV) && PL > 0.0 && PV > 0.0 ||
        return nothing
    abs(PL - PV) <= 2.0e-7 * max(PL, PV) || return nothing
    v.rhoL > v.rhoV * (1.0 + 1.0e-5) || return nothing
    _slope_eta(v.etaL, ctxL, T) > 0.0 || return nothing
    _slope_eta(v.etaV, v.ctxV, T) > 0.0 || return nothing
    P = (PL + PV) / 2.0
    rootsL = _etas_at_pressure(ctxL, T, P, spinsL)
    spinsV = _spinodals(v.ctxV, T)
    rootsV = _etas_at_pressure(v.ctxV, T, P, spinsV)
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing
    rhoL = last(rootsL) / ctxL.c3
    rhoV = first(rootsV) / v.ctxV.c3
    abs(rhoL / v.rhoL - 1.0) < 1.0e-5 || return nothing
    abs(rhoV / v.rhoV - 1.0) < 1.0e-5 || return nothing
    qL, muL = _chemical(T, rhoL, x, m, sigma, epsilon, kij, ctxL)
    qV, muV = _chemical(T, rhoV, v.y, m, sigma, epsilon, kij, v.ctxV)
    qL.Z > 0.0 && qV.Z > 0.0 || return nothing
    lnL = muL .- log(qL.Z)
    lnV = muV .- log(qV.Z)
    mismatch = log.(x) .+ lnL .- log.(v.y) .- lnV
    maximum(abs.(mismatch)) < 5.0e-7 || return nothing
    return (P_Pa=P, y_vapor=copy(v.y),
            rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
            lnphi_liquid=lnL, lnphi_vapor=lnV, converged=true)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point using pressure and chemical-potential
equality. The returned liquid is the highest stable density root, and the
vapor is the lowest stable root. Endpoint compositions reduce to pure-fluid
saturation. A failed search or absence of distinct coexisting phases raises
a descriptive error instead of returning a trivial single-phase solution.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, mv, sv, ev, kv = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(DimensionMismatch("bubble_point requires exactly two components"))
    _masses(molar_mass_g_mol, 2)
    ctxL = _context(T, x, mv, sv, ev, kv)
    spinsL = _spinodals(ctxL, T)
    active = findall(t -> t > 0.0, x)
    if length(active) == 1
        sat = _pure_saturation(ctxL, T, spinsL)
        sat === nothing &&
            error("no distinct pure-fluid saturation phases were found at this temperature")
        qL, muL = _chemical(T, sat.rhoL, x, mv, sv, ev, kv, ctxL)
        qV, muV = _chemical(T, sat.rhoV, x, mv, sv, ev, kv, ctxL)
        lnL = muL .- log(qL.Z)
        lnV = muV .- log(qV.Z)
        k = only(active)
        abs(lnL[k] - lnV[k]) < 5.0e-7 ||
            error("pure saturation fugacity verification failed")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhoL,
                rho_vapor_mol_m3=sat.rhoV,
                lnphi_liquid=lnL, lnphi_vapor=lnV, converged=true)
    end

    scale = R * T / ctxL.c3
    isfinite(scale) && scale > 0.0 ||
        error("invalid characteristic pressure scale")
    vapor_pressures = zeros(2)
    for i in 1:2
        xp = zeros(2)
        xp[i] = 1.0
        cp = _context(T, xp, mv, sv, ev, kv)
        sat = try
            _pure_saturation(cp, T)
        catch err
            err isa ErrorException || rethrow()
            nothing
        end
        # This scale is solely an initial guess if pure saturation is absent.
        vapor_pressures[i] = sat === nothing ? 0.05 * R * T / cp.c3 : sat.P
    end
    P0 = sum(x .* vapor_pressures)
    y0 = x .* vapor_pressures
    y0 ./= sum(y0)

    # A parameter-based volatility guess supplements the pure-saturation
    # initialization for mixtures containing supercritical components.
    logweights = log.(x) .- 6.0 .* mv .* ev ./ T
    logweights .-= maximum(logweights)
    weights = exp.(logweights)
    weights ./= sum(weights)
    ys = unique(clamp.([y0[1], weights[1], x[1], 0.98, 0.02],
                       1.0e-10, 1.0 - 1.0e-10))
    pressures = [P0, 0.3 * P0, 3.0 * P0,
                 1.0e-5 * scale, 0.001 * scale, 0.02 * scale, 0.1 * scale]
    initial_roots = _etas_at_pressure(ctxL, T, P0, spinsL)
    first_eta = length(initial_roots) >= 2 ? last(initial_roots) : 0.40
    liquid_etas = unique([first_eta, 0.35, 0.50, 0.22])

    for eL in liquid_etas, guessP in pressures, y1 in ys
        y = [y1, 1.0 - y1]
        cpV = _context(T, y, mv, sv, ev, kv)
        eV = clamp(guessP / (R * T) * cpV.c3, 1.0e-16, 0.15)
        rhoL0 = eL / ctxL.c3
        rhoV0 = eV / cpV.c3
        rhoL0 > rhoV0 * (1.0 + 1.0e-5) || continue
        start = [_logit(eL / ETA_MAX), _logit(eV / ETA_MAX), _logit(y1)]
        trial = _bubble_newton(start, T, x, mv, sv, ev, kv, ctxL)
        trial === nothing && continue
        result = _verify_bubble(trial, T, x, mv, sv, ev, kv, ctxL, spinsL)
        result === nothing || return result
    end
    error("bubble-point search did not find distinct stable phases with equal fugacities; the temperature may be outside the coexistence region")
end