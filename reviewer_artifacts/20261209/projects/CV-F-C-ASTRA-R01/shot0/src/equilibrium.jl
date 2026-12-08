function _pure_parameters(p, i)
    return _parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

# Pure saturation is also used for binary endpoint limits and initial guesses.
function _pure_saturation(T, p)
    x = [1.0]
    c = _context(T, x, p)
    sp = _spinodals(c)
    length(sp) >= 2 || return nothing
    pmax = _pressure_eta(T, sp[1], c)
    pmin = _pressure_eta(T, sp[end], c)
    isfinite(pmax) && isfinite(pmin) && pmax > max(0.0, pmin) ||
        return nothing

    gap = pmax - max(0.0, pmin)
    plo = pmin > 0.0 ? pmin + 1.0e-9 * gap : pmax * 1.0e-16
    phi = pmax - 1.0e-9 * gap
    0.0 < plo < phi || return nothing

    function difference(logP)
        roots = _rootetas(T, exp(logP), c; spin=sp)
        length(roots) >= 2 || return NaN
        return _gibbs_eta(roots[end], c) - _gibbs_eta(roots[1], c)
    end
    lo, hi = log(plo), log(phi)
    fl, fh = difference(lo), difference(hi)
    bracket = nothing
    if isfinite(fl) && isfinite(fh) &&
       (fl == 0.0 || fh == 0.0 || signbit(fl) != signbit(fh))
        bracket = (lo, hi)
    else
        points = collect(range(lo, hi, length=80))
        previous = points[1]
        fp = difference(previous)
        for point in points[2:end]
            fq = difference(point)
            if isfinite(fp) && isfinite(fq) &&
               (fp == 0.0 || fq == 0.0 || signbit(fp) != signbit(fq))
                bracket = (previous, point)
                break
            end
            previous, fp = point, fq
        end
    end
    bracket === nothing && return nothing
    logP = _bisect(difference, bracket[1], bracket[2])
    P = exp(logP)
    roots = _rootetas(T, P, c; spin=sp)
    length(roots) >= 2 || return nothing
    el, ev = roots[end], roots[1]
    el / ev > 1.0001 || return nothing
    return (
        P=P, rhol=el / c.c, rhov=ev / c.c,
        etal=el, etav=ev
    )
end

function _vapor_composition(q)
    if q >= 0.0
        t = exp(-q)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(q)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _logsumexp(v)
    a = maximum(v)
    return a + log(sum(exp.(v .- a)))
end

# Unknowns are log(eta_liquid), log(eta_vapor), and log(y1/y2).
# Chemical potentials use log(rho*x)+mu_res, so intermediate negative
# pressures do not require evaluating log(P) or log(Z).
function _bubble_values(u, T, x, p, cl)
    all(isfinite, u) || return nothing
    -700.0 < u[1] < log(ETA_MAX) || return nothing
    -700.0 < u[2] < log(ETA_MAX) || return nothing
    abs(u[3]) < 650.0 || return nothing
    el, ev = exp(u[1]), exp(u[2])
    y = _vapor_composition(u[3])
    cv = _context(T, y, p)
    rhol, rhov = el / cl.c, ev / cv.c
    rhol > rhov * 1.000001 || return nothing
    liquid = _chemical(T, el, x, p, cl)
    vapor = _chemical(T, ev, y, p, cv)
    pl = rhol * liquid.Z
    pv = rhov * vapor.Z
    scale = sqrt(rhol) * sqrt(rhov)
    f = [
        (pl - pv) / scale,
        log(rhol) + log(x[1]) + liquid.mu[1] -
        log(rhov) - log(y[1]) - vapor.mu[1],
        log(rhol) + log(x[2]) + liquid.mu[2] -
        log(rhov) - log(y[2]) - vapor.mu[2]
    ]
    all(isfinite, f) || return nothing
    return (
        f=f, liquid=liquid, vapor=vapor, y=y, cl=cl, cv=cv,
        el=el, ev=ev, pl=R * T * pl, pv=R * T * pv
    )
end

function _newton_bubble(initial, T, x, p, cl)
    u = copy(initial)
    current = _bubble_values(u, T, x, p, cl)
    current === nothing && return nothing
    for _ in 1:110
        f = current.f
        if maximum(abs.(f)) < 2.0e-10
            return current
        end
        jac = zeros(3, 3)
        for k in 1:3
            step = 8.0e-6 * max(1.0, abs(u[k]))
            up, um = copy(u), copy(u)
            up[k] += step
            um[k] -= step
            vp = _bubble_values(up, T, x, p, cl)
            vm = _bubble_values(um, T, x, p, cl)
            if vp !== nothing && vm !== nothing
                jac[:, k] = (vp.f .- vm.f) ./ (2.0 * step)
            elseif vp !== nothing
                jac[:, k] = (vp.f .- f) ./ step
            elseif vm !== nothing
                jac[:, k] = (f .- vm.f) ./ step
            else
                return nothing
            end
        end
        delta = try
            -(jac \ f)
        catch
            return nothing
        end
        all(isfinite, delta) || return nothing
        limiter = max(1.0, abs(delta[1]) / 0.4,
                      abs(delta[2]) / 2.5, abs(delta[3]) / 4.0)
        delta ./= limiter
        merit = dot(f, f)
        accepted = false
        alpha = 1.0
        for _ in 1:26
            trial_u = u .+ alpha .* delta
            trial = _bubble_values(trial_u, T, x, p, cl)
            if trial !== nothing &&
               dot(trial.f, trial.f) < merit * (1.0 - 1.0e-4 * alpha)
                u, current = trial_u, trial
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message
    )
end

function _validated_bubble(v, T, p)
    v === nothing && return nothing
    P = (v.pl + v.pv) / 2.0
    isfinite(P) && P > 0.0 || return nothing
    relative_pressure = abs(v.pl - v.pv) / P
    relative_pressure < 2.0e-7 || return nothing
    maximum(abs.(v.f[2:3])) < 2.0e-8 || return nothing
    v.liquid.rho / v.vapor.rho > 1.0001 || return nothing
    _slope(v.el, v.cl) > 0.0 && _slope(v.ev, v.cv) > 0.0 ||
        return nothing

    # Exclude internal or metastable-density branches masquerading as vapor.
    liquid_roots = _rootetas(T, P, v.cl)
    vapor_roots = _rootetas(T, P, v.cv)
    isempty(liquid_roots) && return nothing
    isempty(vapor_roots) && return nothing
    abs(log(v.el / liquid_roots[end])) < 2.0e-5 || return nothing
    abs(log(v.ev / vapor_roots[1])) < 2.0e-5 || return nothing

    return (
        P_Pa=P, y_vapor=v.y ./ sum(v.y),
        rho_liquid_mol_m3=v.liquid.rho,
        rho_vapor_mol_m3=v.vapor.rho,
        converged=true,
        fugacity_log_residual=maximum(abs.(v.f[2:3])),
        pressure_relative_residual=relative_pressure,
        message="Converged to distinct mechanically stable liquid and vapor"
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from pressure and component chemical-potential
equality. Returns converged=false if a distinct admissible solution is not
found. Binary endpoints are evaluated as pure saturation limits.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    p.n == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        sat = _pure_saturation(T, _pure_parameters(p, i))
        sat === nothing &&
            return _bubble_failure("No distinct pure-component saturation solution")
        return (
            P_Pa=sat.P, y_vapor=copy(x),
            rho_liquid_mol_m3=sat.rhol,
            rho_vapor_mol_m3=sat.rhov,
            converged=true, message="Converged pure-component endpoint"
        )
    end

    cl = _context(T, x, p)
    spinl = _spinodals(cl)
    seeds = Vector{Vector{Float64}}()

    function addseed(el, ev, q)
        isfinite(el) && isfinite(ev) && isfinite(q) || return
        0.0 < el < ETA_MAX || return
        q = clamp(q, -600.0, 600.0)
        y = _vapor_composition(q)
        cv = _context(T, y, p)
        ev = min(ev, 0.8 * (el / cl.c) * cv.c, ETA_MAX * 0.9)
        ev = max(ev, 1.0e-16)
        0.0 < ev < ETA_MAX || return
        push!(seeds, [log(el), log(ev), q])
        return
    end

    # Parameterized pure EOS calculations supply a Raoult-like initial guess.
    sats = [_pure_saturation(T, _pure_parameters(p, i)) for i in 1:2]
    if all(s -> s !== nothing, sats)
        guessP = x[1] * sats[1].P + x[2] * sats[2].P
        y = [x[1] * sats[1].P, x[2] * sats[2].P]
        y ./= sum(y)
        cv = _context(T, y, p)
        lr = _rootetas(T, guessP, cl; spin=spinl)
        vr = _rootetas(T, guessP, cv)
        if !isempty(lr) && !isempty(vr)
            addseed(lr[end], vr[1], log(y[1]) - log(y[2]))
        end
    end

    # Liquid chemical potentials give ideal-vapor estimates even when an
    # individual component is supercritical and has no pure saturation pressure.
    tinyP = max(1.0e-3, R * T / cl.c * 1.0e-10)
    lowroots = _rootetas(T, tinyP, cl; spin=spinl)
    liquid_guesses = Float64[]
    if !isempty(lowroots) && lowroots[end] > 0.06
        push!(liquid_guesses, lowroots[end])
    end
    if !isempty(spinl)
        candidate = 1.05 * spinl[end]
        0.06 < candidate < ETA_MAX && push!(liquid_guesses, candidate)
    end
    append!(liquid_guesses, [0.18, 0.25, 0.32, 0.40, 0.48, 0.56, 0.64])
    for el in liquid_guesses
        sl = _chemical(T, el, x, p, cl)
        logs = [log(sl.rho) + log(x[i]) + sl.mu[i] for i in 1:2]
        all(isfinite, logs) || continue
        q = clamp(logs[1] - logs[2], -600.0, 600.0)
        y = _vapor_composition(q)
        cv = _context(T, y, p)
        log_ev = _logsumexp(logs) + log(cv.c)
        ev = exp(clamp(log_ev, log(1.0e-14), log(0.18)))
        addseed(el, ev, q)
    end

    # First try physically informed seeds.
    for seed in seeds
        result = _validated_bubble(_newton_bubble(seed, T, x, p, cl), T, p)
        result !== nothing && return result
    end

    # Multistart fallback for asymmetric or strongly nonideal binaries.
    base_el = !isempty(lowroots) && lowroots[end] > 0.08 ?
              lowroots[end] : 0.35
    empty!(seeds)
    compositions = unique([x[1], 0.02, 0.10, 0.30, 0.50, 0.70, 0.90, 0.98])
    for y1 in compositions, ev in (0.003, 0.03, 0.12)
        addseed(base_el, ev, log(y1) - log1p(-y1))
    end
    for seed in seeds
        result = _validated_bubble(_newton_bubble(seed, T, x, p, cl), T, p)
        result !== nothing && return result
    end
    return _bubble_failure(
        "No distinct admissible vapor-liquid solution found; the state may be " *
        "above its phase envelope or the nonlinear solve may have failed"
    )
end