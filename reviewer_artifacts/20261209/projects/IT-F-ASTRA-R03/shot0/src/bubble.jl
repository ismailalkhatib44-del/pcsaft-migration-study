function _bubble_failure(x, message)
    return (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message=message,
    )
end

function _pure_parameters(p, i)
    return Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

function _saturation_difference(P, iso)
    roots = _density_roots(P, iso)
    length(roots) >= 2 || return nothing
    el, ev = last(roots), first(roots)
    el > ev * 1.0001 || return nothing
    sl, sv = _at_eta(el, iso.ctx), _at_eta(ev, iso.ctx)
    # At equal pressure, equality of log(rho)+mu_res/RT is equivalent to
    # equality of log fugacity. This expression is well-conditioned at low P.
    delta = log(el / ev) + sl.a + sl.Z - sv.a - sv.Z
    return (delta=delta, etaL=el, etaV=ev)
end

function _pure_saturation(T, p)
    ctx = _prepare(T, [1.0], p)
    iso = _isotherm(ctx)
    length(iso.intervals) >= 2 || return nothing
    vapor = first(iso.intervals)
    liquid = last(iso.intervals)
    pmin = max(0.0, vapor[3], liquid[3])
    pmax = min(vapor[4], liquid[4])
    isfinite(pmax) && pmax > pmin || return nothing
    span = pmax - pmin
    low = pmin > 0 ? pmin + 1.0e-9 * span : pmax * 1.0e-14
    high = pmax - 1.0e-9 * span
    0 < low < high || return nothing
    fl = _saturation_difference(low, iso)
    fh = _saturation_difference(high, iso)

    # Very small target pressures can be below the numerical resolution of a
    # dense root. Move the lower endpoint inward only until it is resolvable.
    for iteration in 1:12
        fl !== nothing && break
        low *= 10
        low < high || return nothing
        fl = _saturation_difference(low, iso)
    end
    (fl === nothing || fh === nothing) && return nothing
    signbit(fl.delta) != signbit(fh.delta) || return nothing
    ulo, uhi = log(low), log(high)
    for iteration in 1:100
        u = (ulo + uhi) / 2
        P = exp(u)
        f = _saturation_difference(P, iso)
        f === nothing && return nothing
        if abs(f.delta) < 2.0e-10
            return (
                P_Pa=P,
                rho_liquid_mol_m3=f.etaL / ctx.factor,
                rho_vapor_mol_m3=f.etaV / ctx.factor,
                etaL=f.etaL, etaV=f.etaV,
                residual=abs(f.delta),
            )
        end
        if signbit(f.delta) == signbit(fl.delta)
            ulo = u
            fl = f
        else
            uhi = u
        end
    end
    return nothing
end

# Evaluate both logistic tails independently so a trace second component is
# not lost by subtracting a rounded y1 from unity.
function _logistic_composition(v)
    if v >= 0
        t = exp(-v)
        return [1 / (1 + t), t / (1 + t)]
    else
        t = exp(v)
        return [t / (1 + t), 1 / (1 + t)]
    end
end

function _bubble_values(w, ctxL, p, x, pressure_scale)
    all(isfinite, w) || return nothing
    -700 < w[1] < log(ETA_MAX) || return nothing
    -700 < w[2] < log(ETA_MAX) || return nothing
    abs(w[3]) < 700 || return nothing
    etaL, etaV = exp(w[1]), exp(w[2])
    y = _logistic_composition(w[3])
    ctxV = _prepare(ctxL.T, y, p)
    rhoL, rhoV = etaL / ctxL.factor, etaV / ctxV.factor
    rhoL > rhoV * 1.00001 || return nothing

    l = _chemical(ctxL, etaL, p)
    v = _chemical(ctxV, etaV, p)
    PL = rhoL * R * ctxL.T * l.eos.Z
    PV = rhoV * R * ctxL.T * v.eos.Z
    log_density_ratio = log(rhoL) - log(rhoV)
    F = [
        (PL - PV) / pressure_scale,
        log_density_ratio + log(x[1]) - log(y[1]) + l.mu[1] - v.mu[1],
        log_density_ratio + log(x[2]) - log(y[2]) + l.mu[2] - v.mu[2],
    ]
    all(isfinite, F) || return nothing
    return (F=F, PL=PL, PV=PV, etaL=etaL, etaV=etaV,
            rhoL=rhoL, rhoV=rhoV, y=y, ctxV=ctxV)
end

function _finish_bubble(values, isoL, p, x, iteration)
    P = (values.PL + values.PV) / 2
    isfinite(P) && P > 0 || return nothing
    # Project onto the requested outer mechanically stable branches. This
    # rejects unstable solutions and convergence toward the homogeneous root.
    rootsL = _density_roots(P, isoL)
    rootsV = _density_roots(P, _isotherm(values.ctxV))
    (isempty(rootsL) || isempty(rootsV)) && return nothing
    etaL, etaV = last(rootsL), first(rootsV)
    rhoL = etaL / isoL.ctx.factor
    rhoV = etaV / values.ctxV.factor
    rhoL > rhoV * 1.0001 || return nothing
    l = _chemical(isoL.ctx, etaL, p)
    v = _chemical(values.ctxV, etaV, p)
    lnphiL = l.mu .- log(l.eos.Z)
    lnphiV = v.mu .- log(v.eos.Z)
    residual = maximum(abs.(log.(x) .+ lnphiL .-
                            log.(values.y) .- lnphiV))
    isfinite(residual) && residual < 2.0e-7 || return nothing
    return (
        P_Pa=P,
        y_vapor=copy(values.y),
        rho_liquid_mol_m3=rhoL,
        rho_vapor_mol_m3=rhoV,
        lnphi_liquid=lnphiL,
        lnphi_vapor=lnphiV,
        fugacity_log_residual=residual,
        iterations=iteration,
        converged=true,
    )
end

function _bubble_trial(isoL, p, x, etaL, etaV, y, pressure_scale)
    0 < etaL < ETA_MAX && 0 < etaV < ETA_MAX || return nothing
    all(t -> t > 0, y) || return nothing
    w = [log(etaL), log(etaV), log(y[1]) - log(y[2])]
    ctxL = isoL.ctx
    for iteration in 1:75
        current = _bubble_values(w, ctxL, p, x, pressure_scale)
        current === nothing && return nothing
        merit = maximum(abs.(current.F))
        if merit < 1.0e-8
            return _finish_bubble(current, isoL, p, x, iteration)
        end

        J = zeros(3, 3)
        h = 2.0e-5
        for j in 1:3
            wp, wm = copy(w), copy(w)
            wp[j] += h
            wm[j] -= h
            fp = _bubble_values(wp, ctxL, p, x, pressure_scale)
            fm = _bubble_values(wm, ctxL, p, x, pressure_scale)
            if fp !== nothing && fm !== nothing
                J[:, j] = (fp.F - fm.F) / (2 * h)
            elseif fp !== nothing
                J[:, j] = (fp.F - current.F) / h
            elseif fm !== nothing
                J[:, j] = (current.F - fm.F) / h
            else
                return nothing
            end
        end

        step = try
            -(J \ current.F)
        catch err
            if err isa SingularException || err isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        limiter = max(1.0, abs(step[1]) / 0.8,
                      abs(step[2]) / 0.8, abs(step[3]) / 2.0)
        step ./= limiter
        accepted = false
        damping = 1.0
        for backtrack in 1:18
            candidate_w = w .+ damping .* step
            candidate = _bubble_values(candidate_w, ctxL, p, x, pressure_scale)
            if candidate !== nothing &&
               maximum(abs.(candidate.F)) < (1 - 1.0e-4 * damping) * merit
                w = candidate_w
                accepted = true
                break
            end
            damping /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function _seed_from_liquid(ctxL, eta, p, x)
    chemical = _chemical(ctxL, eta, p)
    rho = eta / ctxL.factor
    logf = log.(x) .+ log(rho * R * ctxL.T) .+ chemical.mu
    all(isfinite, logf) || return nothing
    top = maximum(logf)
    weights = exp.(logf .- top)
    sw = sum(weights)
    logP = top + log(sw)
    -600 < logP < 600 || return nothing
    y = weights ./ sw
    all(t -> t > 0, y) || return nothing
    return (exp(logP), y)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal binary vapor-liquid equilibrium from pressure equality and
both component chemical-potential equalities. Endpoint compositions use
pure-fluid saturation. Returns converged=false if distinct coexisting
phases cannot be resolved. No external component database is used.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    X, p = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(X))
    active = findall(t -> t > 0, X)

    if length(active) == 1
        i = only(active)
        sat = _pure_saturation(T, _pure_parameters(p, i))
        sat === nothing &&
            return _bubble_failure(X, "no resolvable pure-fluid coexistence at this temperature")
        return (
            P_Pa=sat.P_Pa,
            y_vapor=copy(X),
            rho_liquid_mol_m3=sat.rho_liquid_mol_m3,
            rho_vapor_mol_m3=sat.rho_vapor_mol_m3,
            fugacity_log_residual=sat.residual,
            converged=true,
        )
    end

    length(X) == 2 || throw(ArgumentError("bubble_point requires a binary composition"))
    ctxL = _prepare(T, X, p)
    isoL = _isotherm(ctxL)
    pressure_unit = R * T / ctxL.factor
    seeds = Tuple{Float64,Vector{Float64}}[]

    # A low-pressure dense phase supplies an initial liquid fugacity estimate.
    if !isempty(isoL.intervals)
        dense = last(isoL.intervals)
        probe = max(pressure_unit * 1.0e-8,
                    dense[3] + 1.0e-5 * max(abs(dense[3]), pressure_unit * 0.01))
        if dense[3] < probe < dense[4]
            roots = _density_roots(probe, isoL)
            if !isempty(roots)
                seed = _seed_from_liquid(ctxL, last(roots), p, X)
                seed !== nothing && push!(seeds, seed)
            end
        end
    end

    # Pure saturation pressures are only initial guesses. A supercritical
    # component uses an EOS-derived pressure scale instead.
    ps = zeros(2)
    for i in 1:2
        pure = _pure_parameters(p, i)
        sat = _pure_saturation(T, pure)
        if sat === nothing
            pc = _prepare(T, [1.0], pure)
            ps[i] = max(abs(_pressure_eta(0.08, pc)),
                        R * T / pc.factor * 0.005)
        else
            ps[i] = sat.P_Pa
        end
    end
    weights = X .* ps
    push!(seeds, (sum(weights), weights ./ sum(weights)))
    for eta in (0.35, 0.48)
        seed = _seed_from_liquid(ctxL, eta, p, X)
        seed !== nothing && push!(seeds, seed)
    end

    for (guess, y) in seeds
        isfinite(guess) && guess > 0 || continue
        ctxV = _prepare(T, y, p)
        isoV = _isotherm(ctxV)
        for multiplier in (1.0, 0.4, 2.5)
            P = guess * multiplier
            isfinite(P) && P > 0 || continue
            rootsL = _density_roots(P, isoL)
            rootsV = _density_roots(P, isoV)
            etaL = isempty(rootsL) ? 0.48 : last(rootsL)
            etaV = isempty(rootsV) ?
                   clamp(P * ctxV.factor / (R * T), 1.0e-12, 0.03) :
                   first(rootsV)
            if etaL / ctxL.factor <= etaV / ctxV.factor * 1.001
                etaL = 0.48
                etaV = min(etaV, 0.005)
            end
            result = _bubble_trial(isoL, p, X, etaL, etaV, y, P)
            result !== nothing && return result
        end
    end

    # Additional density/composition starts cover cases in which the liquid
    # isotherm has only one stable root or a poor ideal-vapor initialization.
    for y1 in (0.05, 0.5, 0.95), etaL in (0.35, 0.52), etaV in (0.0001, 0.005, 0.04)
        y = [y1, 1 - y1]
        ctxV = _prepare(T, y, p)
        scale = max(etaV * R * T / ctxV.factor, pressure_unit * 1.0e-10)
        result = _bubble_trial(isoL, p, X, etaL, etaV, y, scale)
        result !== nothing && return result
    end

    return _bubble_failure(
        X,
        "no distinct vapor-liquid bubble solution converged; the state may be supercritical or too close to criticality",
    )
end