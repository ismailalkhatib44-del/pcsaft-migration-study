function _failed_bubble(n, message)
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message=message
    )
end

function _logistic(t)
    if t >= 0.0
        q = exp(-t)
        return 1.0 / (1.0 + q)
    end
    q = exp(t)
    return q / (1.0 + q)
end

# Computing both entries separately preserves very small trace fractions.
function _binary_composition(t)
    if t >= 0.0
        q = exp(-t)
        return [1.0 / (1.0 + q), q / (1.0 + q)]
    end
    q = exp(t)
    return [q / (1.0 + q), 1.0 / (1.0 + q)]
end

_eta_coordinate(eta) = log(eta) - log(ETA_SEARCH_MAX - eta)

# Unknowns are two transformed packing fractions and log(y1/y2).
# Chemical-potential residuals do not require positive intermediate pressures.
function _bubble_residual(u, T, x, p, cL)
    etaL = ETA_SEARCH_MAX * _logistic(u[1])
    etaV = ETA_SEARCH_MAX * _logistic(u[2])
    y = _binary_composition(u[3])
    cV = _eta_factor(T, y, p)
    rhoL, rhoV = etaL / cL, etaV / cV
    rhoL > 0.0 && rhoV > 0.0 && all(t -> t > 0.0, y) || return nothing
    sl, mul = _chemical(T, rhoL, x, p)
    sv, muv = _chemical(T, rhoV, y, p)
    dr = log(rhoL) - log(rhoV)
    abs(dr) < 700.0 || return nothing

    # Pressure balance scaled to the current ideal vapor pressure. asinh
    # remains defined while the liquid iterate passes through negative P.
    f = [
        asinh(exp(dr) * sl.Z) - asinh(sv.Z),
        dr + log(x[1]) - log(y[1]) + mul[1] - muv[1],
        dr + log(x[2]) - log(y[2]) + mul[2] - muv[2]
    ]
    all(isfinite, f) || return nothing
    return (
        f=f, rhoL=rhoL, rhoV=rhoV, y=y,
        pL=rhoL * R * T * sl.Z,
        pV=rhoV * R * T * sv.Z
    )
end

function _newton_bubble(seed, T, x, p, cL)
    u = copy(seed)
    q = _bubble_residual(u, T, x, p, cL)
    q === nothing && return nothing
    for iteration in 1:100
        if maximum(abs, q.f) < 2.0e-9
            q.rhoL > q.rhoV * 1.001 || return nothing
            return q
        end
        jac = zeros(3, 3)
        for j in 1:3
            h = 1.0e-5
            up, down = copy(u), copy(u)
            up[j] += h
            down[j] -= h
            qp = _bubble_residual(up, T, x, p, cL)
            qm = _bubble_residual(down, T, x, p, cL)
            (qp === nothing || qm === nothing) && return nothing
            jac[:, j] = (qp.f .- qm.f) ./ (2.0 * h)
        end
        all(isfinite, jac) || return nothing
        direction = try
            -(jac \ q.f)
        catch err
            err isa SingularException || rethrow()
            fill(NaN, 3)
        end
        merit = sum(abs2, q.f)
        accepted = false
        for method in 1:4
            if method > 1 || !all(isfinite, direction)
                damping = 10.0^(2 * method - 8) * max(sum(abs2, jac), 1.0)
                direction = -((transpose(jac) * jac + damping * I) \
                              (transpose(jac) * q.f))
            end
            all(isfinite, direction) || continue
            biggest = maximum(abs, direction)
            if biggest > 4.0
                direction *= 4.0 / biggest
            end
            alpha = 1.0
            for line_iteration in 1:18
                trial = u .+ alpha .* direction
                trial[1] = clamp(trial[1], -650.0, 35.0)
                trial[2] = clamp(trial[2], -650.0, 35.0)
                trial[3] = clamp(trial[3], -650.0, 650.0)
                qt = _bubble_residual(trial, T, x, p, cL)
                if qt !== nothing && qt.rhoL > qt.rhoV * 1.00001 &&
                   sum(abs2, qt.f) < merit * (1.0 - 1.0e-4 * alpha)
                    u, q = trial, qt
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        if !accepted
            if maximum(abs, q.f) < 1.0e-7 && q.rhoL > q.rhoV * 1.001
                return q
            end
            return nothing
        end
    end
    return nothing
end

function _check_bubble(q, T, x, p)
    q.rhoL > q.rhoV * 1.001 || return nothing
    q.pL > 0.0 && q.pV > 0.0 || return nothing
    pressure = 0.5 * (q.pL + q.pV)
    abs(q.pL - q.pV) <= max(1.0e-6, 3.0e-7 * pressure) || return nothing
    _pressure_slope(T, q.rhoL, x, p) > 0.0 || return nothing
    _pressure_slope(T, q.rhoV, q.y, p) > 0.0 || return nothing

    # Verify that the candidate uses the dense liquid and dilute vapor roots,
    # and refine both densities at exactly the same output pressure.
    liquid_roots = _density_roots(T, pressure, x, p)
    vapor_roots = _density_roots(T, pressure, q.y, p)
    (isempty(liquid_roots) || isempty(vapor_roots)) && return nothing
    rl, rv = last(liquid_roots), first(vapor_roots)
    abs(log(rl / q.rhoL)) < 2.0e-4 || return nothing
    abs(log(rv / q.rhoV)) < 2.0e-4 || return nothing
    rl > rv * 1.001 || return nothing
    sl, mul = _chemical(T, rl, x, p)
    sv, muv = _chemical(T, rv, q.y, p)
    sl.Z > 0.0 && sv.Z > 0.0 || return nothing
    lpl = mul .- log(sl.Z)
    lpv = muv .- log(sv.Z)
    mismatch = log.(x) .+ lpl .- log.(q.y) .- lpv
    maximum(abs, mismatch) < 5.0e-7 || return nothing
    return (
        P_Pa=pressure,
        y_vapor=q.y ./ sum(q.y),
        rho_liquid_mol_m3=rl,
        rho_vapor_mol_m3=rv,
        lnphi_liquid=lpl,
        lnphi_vapor=lpv,
        fugacity_log_residual=maximum(abs, mismatch),
        converged=true,
        message="pressure and component fugacities equilibrated"
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal non-associating binary bubble point. Returns pressure, vapor
composition, both molar densities, and a convergence flag. Pure components
and binary composition endpoints use a pure-fluid saturation calculation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _model(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    x = _composition(x_liquid, n)
    _masses(molar_mass_g_mol, n)

    active = findall(t -> t > 0.0, x)
    if length(active) == 1
        index = active[1]
        pure = _saturation(T, _pure_model(p, index))
        pure === nothing &&
            return _failed_bubble(n, "no distinct pure saturation phases were found")
        y = zeros(n)
        y[index] = 1.0
        return (
            P_Pa=pure.P, y_vapor=y,
            rho_liquid_mol_m3=pure.rl, rho_vapor_mol_m3=pure.rv,
            converged=true, message="pure-fluid saturation endpoint"
        )
    end

    iso = _isotherm(T, x, p)
    cL = iso.c
    liquid_seeds = Float64[]
    if !isempty(iso.branches)
        dense = last(iso.branches)
        if dense[3] < 0.0 < dense[4]
            push!(liquid_seeds, _branch_root(T, 0.0, x, p, cL, dense))
        end
        lower_pressure = max(0.0, dense[3])
        if dense[4] > lower_pressure
            trial_pressure = lower_pressure +
                             0.001 * (dense[4] - lower_pressure)
            push!(liquid_seeds,
                  _branch_root(T, trial_pressure, x, p, cL, dense))
        end
    end
    append!(liquid_seeds, [0.35, 0.45, 0.25, 0.55, 0.18, 0.62, 0.12, 0.08])

    # At low vapor density, equilibrium implies
    # rhoV*y_i = rhoL*x_i*exp(mu_i^res/(R*T)).
    # This supplies parameter-based starts without critical-property tables.
    for initial_eta in unique(liquid_seeds)
        etaL = clamp(initial_eta, 1.0e-5, 0.70)
        rhoL = etaL / cL
        _, mu = _chemical(T, rhoL, x, p)
        logs = log.(x) .+ mu
        all(isfinite, logs) || continue
        biggest = maximum(logs)
        log_rhoV = log(rhoL) + biggest +
                   log(sum(exp.(logs .- biggest)))
        base_logit = logs[1] - logs[2]
        logits = (
            base_logit, base_logit - 2.5, base_logit + 2.5,
            log(x[1]) - log(x[2]), 0.0, -4.0, 4.0
        )
        for trial_logit in logits
            ell = clamp(trial_logit, -650.0, 650.0)
            y = _binary_composition(ell)
            cV = _eta_factor(T, y, p)
            lr = min(log_rhoV, log(0.6 * rhoL), log(0.16 / cV))
            etaV = clamp(exp(max(-650.0, lr + log(cV))),
                         1.0e-280, 0.16)
            seed = [_eta_coordinate(etaL), _eta_coordinate(etaV), ell]
            candidate = _newton_bubble(seed, T, x, p, cL)
            candidate === nothing && continue
            checked = _check_bubble(candidate, T, x, p)
            checked === nothing || return checked
        end
    end
    return _failed_bubble(
        n,
        "no distinct stable liquid/vapor bubble solution converged; " *
        "the state may be outside VLE or too close to a critical point"
    )
end