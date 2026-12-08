_pressure_tolerance(P) = max(1.0e-7, 1.0e-10 * P)

function _slope_extremum(c, lo, hi, sense)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a, b = lo, hi
    u = b - ratio * (b - a)
    v = a + ratio * (b - a)
    fu = sense * _density_eval(c, u).qp
    fv = sense * _density_eval(c, v).qp
    for unused in 1:44
        if fu < fv
            b, v, fv = v, u, fu
            u = b - ratio * (b - a)
            fu = sense * _density_eval(c, u).qp
        else
            a, u, fu = u, v, fv
            v = a + ratio * (b - a)
            fv = sense * _density_eval(c, v).qp
        end
    end
    0.5 * (a + b)
end

function _slope_zero(c, lo, hi)
    flo = _density_eval(c, lo).qp
    for unused in 1:70
        mid = 0.5 * (lo + hi)
        fm = _density_eval(c, mid).qp
        if fm == 0.0 || hi - lo <= 2.0e-14
            return mid
        end
        if (flo < 0.0) == (fm < 0.0)
            lo, flo = mid, fm
        else
            hi = mid
        end
    end
    0.5 * (lo + hi)
end

# Sampling locates pressure roots and extrema of the pressure slope.
# Refining slope extrema helps resolve narrow near-critical unstable regions.
function _build_curve(c)
    top = ETA_MAX * (1.0 - 1.0e-12)
    nodes = [0.0;
             collect(10.0 .^ range(-16.0, log10(0.12), length=110));
             collect(range(1.0e-4, top, length=360))]
    sort!(unique!(nodes))
    vals = [_density_eval(c, u) for u in nodes]
    all(v -> all(isfinite, (v.a, v.Z, v.q, v.qp)), vals) || return nothing

    extras = Float64[]
    for i in 2:(length(nodes) - 1)
        left, center, right = vals[i - 1].qp, vals[i].qp, vals[i + 1].qp
        if center < left && center < right
            push!(extras, _slope_extremum(c, nodes[i - 1], nodes[i + 1], 1.0))
        elseif center > left && center > right
            push!(extras, _slope_extremum(c, nodes[i - 1], nodes[i + 1], -1.0))
        end
    end
    append!(nodes, extras)
    sort!(unique!(nodes))
    vals = [_density_eval(c, u) for u in nodes]

    turns = Float64[]
    for i in 1:(length(nodes) - 1)
        fa, fb = vals[i].qp, vals[i + 1].qp
        if fa == 0.0
            push!(turns, nodes[i])
        elseif (fa < 0.0) != (fb < 0.0)
            push!(turns, _slope_zero(c, nodes[i], nodes[i + 1]))
        end
    end
    for u in extras
        abs(_density_eval(c, u).qp) <= 1.0e-12 && push!(turns, u)
    end
    sort!(unique!(turns))
    append!(nodes, turns)
    sort!(unique!(nodes))
    vals = [_density_eval(c, u) for u in nodes]
    all(v -> all(isfinite, (v.a, v.Z, v.q, v.qp)), vals) || return nothing
    (ctx=c, nodes=nodes, vals=vals, turns=turns)
end

function _refine_root(c, target, lo, hi, ftol)
    flo = _density_eval(c, lo).q - target
    x = lo == 0.0 ? min(target, 0.5 * hi) : 0.5 * (lo + hi)
    if !(lo < x < hi)
        x = 0.5 * (lo + hi)
    end
    bestx = x
    bestf = Inf
    for unused in 1:140
        e = _density_eval(c, x)
        f = e.q - target
        isfinite(f) && isfinite(e.qp) || return nothing
        if abs(f) < bestf
            bestx, bestf = x, abs(f)
        end
        if abs(f) <= ftol && x > 0.0
            return x
        end
        if (flo < 0.0) == (f < 0.0)
            lo, flo = x, f
        else
            hi = x
        end
        candidate = e.qp == 0.0 ? NaN : x - f / e.qp
        if !isfinite(candidate) || !(lo < candidate < hi) || candidate == x
            candidate = lo > 0.0 && hi > 4.0 * lo ?
                        sqrt(lo) * sqrt(hi) : 0.5 * (lo + hi)
        end
        if candidate == lo || candidate == hi
            break
        end
        x = candidate
    end
    bestf <= ftol && bestx > 0.0 ? bestx : nothing
end

function _density_roots(curve, P)
    curve === nothing && return Float64[]
    c = curve.ctx
    scale = _pressure_scale(c)
    isfinite(scale) && scale > 0.0 || return Float64[]
    target = P / scale
    target > 0.0 && isfinite(target) || return Float64[]
    ftol = _pressure_tolerance(P) / scale
    roots = Float64[]

    for i in 1:(length(curve.nodes) - 1)
        lo, hi = curve.nodes[i], curve.nodes[i + 1]
        fa = curve.vals[i].q - target
        fb = curve.vals[i + 1].q - target
        fa == 0.0 && lo > 0.0 && push!(roots, lo)
        if (fa < 0.0 && fb > 0.0) || (fa > 0.0 && fb < 0.0)
            u = _refine_root(c, target, lo, hi, ftol)
            u !== nothing && push!(roots, u)
        end
        if i == length(curve.nodes) - 1 && fb == 0.0
            push!(roots, hi)
        end
    end

    # A double pressure root can coincide with a turning point.
    for u in curve.turns
        abs(_density_eval(c, u).q - target) <= ftol && push!(roots, u)
    end

    sort!(roots)
    stable = Float64[]
    for u in roots
        e = _density_eval(c, u)
        # The small slope tolerance only admits roundoff at a spinodal.
        if u > 0.0 && e.qp >= -1.0e-10 &&
           abs(e.q - target) <= ftol
            if isempty(stable) ||
               abs(u - stable[end]) > 1.0e-8 * max(u, stable[end], 1.0e-12)
                push!(stable, u)
            end
        end
    end
    stable
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Homogeneous state with phase equal to "stable", "vapor", or "liquid".
"stable" minimizes Gibbs energy over mechanically admissible density
roots at the specified composition; it is not a compositional flash.
Sres_J_mol_K uses the same-T,density ideal-gas reference.
Sres_TP_J_mol_K uses the same-T,P ideal-gas reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    xv, p = _parameters(x, m, sigma_A, epsilon_K, kij;
                        masses=molar_mass_g_mol)
    c = _context(T, xv, p)
    curve = _build_curve(c)
    roots = _density_roots(curve, P)
    isempty(roots) &&
        return _state_failure(p.n, "no converged admissible density root")

    eta = roots[1]
    if phase == "liquid"
        eta = roots[end]
    elseif phase == "stable"
        scores = Float64[]
        for u in roots
            e = _density_eval(c, u)
            Z = P / (R * T * _molar_density(c, u))
            push!(scores, e.a + Z - 1.0 - log(Z))
        end
        eta = roots[argmin(scores)]
    end
    _state_from_root(c, eta, P, length(roots))
end

function _bubble_failure(n, message)
    (P_Pa=NaN, y_vapor=fill(NaN, n),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, message=message)
end

function _bubble_result(P, y, cL, etaL, cV, etaV)
    (P_Pa=P, y_vapor=copy(y),
     rho_liquid_mol_m3=_molar_density(cL, etaL),
     rho_vapor_mol_m3=_molar_density(cV, etaV),
     converged=true, message="converged")
end

function _stable_segments(curve)
    knots = [0.0; curve.turns; curve.nodes[end]]
    sort!(unique!(knots))
    segments = Tuple{Float64,Float64}[]
    for i in 1:(length(knots) - 1)
        a, b = knots[i], knots[i + 1]
        if b > a && _density_eval(curve.ctx, 0.5 * (a + b)).qp > 0.0
            push!(segments, (a, b))
        end
    end
    segments
end

function _saturation_pair(curve, logP)
    P = exp(logP)
    isfinite(P) && P > 0.0 || return nothing
    roots = _density_roots(curve, P)
    length(roots) >= 2 || return nothing
    etaV, etaL = roots[1], roots[end]
    log(etaL / etaV) > 1.0e-5 || return nothing
    c = curve.ctx
    v = _density_eval(c, etaV)
    l = _density_eval(c, etaL)
    v.qp > 0.0 && l.qp > 0.0 || return nothing
    # Equality of log(rho) + mu_res/(R*T); thermal wavelength cancels.
    residual = log(etaL / etaV) + l.a + l.Z - v.a - v.Z
    isfinite(residual) || return nothing
    (P=P, etaL=etaL, etaV=etaV, residual=residual, ctx=c)
end

function _pure_saturation(T, p)
    c = _context(T, [1.0], p)
    curve = _build_curve(c)
    curve === nothing && return nothing
    segments = _stable_segments(curve)
    length(segments) >= 2 || return nothing
    gas = segments[1]
    liquid = segments[end]
    scale = _pressure_scale(c)
    pmin = scale * max(0.0, _density_eval(c, gas[1]).q,
                      _density_eval(c, liquid[1]).q)
    pmax = scale * min(_density_eval(c, gas[2]).q,
                      _density_eval(c, liquid[2]).q)
    isfinite(pmax) && pmax > pmin && pmax > 0.0 || return nothing

    margin = max(1.0e-12 * pmax, 1.0e-9 * (pmax - pmin))
    upper = pmax - margin
    upper > 0.0 || return nothing
    loghi = log(upper)
    loglo = if pmin > 0.0
        log(pmin + margin)
    else
        max(log(floatmin(Float64)) + 4.0, log(pmax) - 160.0)
    end
    loglo < loghi || return nothing

    previous = nothing
    previous_logP = loglo
    for lp in range(loglo, loghi, length=100)
        current = _saturation_pair(curve, lp)
        current === nothing && continue
        abs(current.residual) <= 1.0e-10 && return current
        if previous !== nothing &&
           (previous.residual < 0.0) != (current.residual < 0.0)
            lo, hi = previous_logP, lp
            flo = previous.residual
            best = abs(previous.residual) < abs(current.residual) ?
                   previous : current
            for unused in 1:100
                mid = 0.5 * (lo + hi)
                trial = _saturation_pair(curve, mid)
                trial === nothing && return nothing
                abs(trial.residual) < abs(best.residual) && (best = trial)
                abs(trial.residual) <= 1.0e-10 && return trial
                if (flo < 0.0) == (trial.residual < 0.0)
                    lo, flo = mid, trial.residual
                else
                    hi = mid
                end
            end
            return abs(best.residual) <= 2.0e-8 ? best : nothing
        end
        previous = current
        previous_logP = lp
    end
    nothing
end

_sigmoid(u) = u >= 0.0 ? 1.0 / (1.0 + exp(-u)) : exp(u) / (1.0 + exp(u))
_softplus(u) = max(u, 0.0) + log1p(exp(-abs(u)))
_logsigmoid(u) = -_softplus(-u)
_logit(u) = log(u) - log1p(-u)
_eta_coordinate(eta) = _logit(clamp(eta / ETA_MAX, 1.0e-300, 1.0 - 1.0e-13))

function _bubble_trial(cL, u)
    all(isfinite, u) || return nothing
    -700.0 < u[1] < 30.0 && -700.0 < u[2] < 30.0 &&
        -700.0 < u[3] < 700.0 || return nothing
    etaL = ETA_MAX * _sigmoid(u[1])
    etaV = ETA_MAX * _sigmoid(u[2])
    etaL > 0.0 && etaV > 0.0 || return nothing
    y = [_sigmoid(u[3]), _sigmoid(-u[3])]
    cV = _context(cL.T, y, cL.model)
    l = _chemical(cL, etaL)
    v = _chemical(cV, etaV)
    rhoL = _molar_density(cL, etaL)
    rhoV = _molar_density(cV, etaV)
    rhoL > 0.0 && rhoV > 0.0 || return nothing

    dr = log(rhoL) - log(rhoV)
    raw = [
        (rhoL * l.Z - rhoV * v.Z) / (rhoL + rhoV),
        log(cL.x[1]) - _logsigmoid(u[3]) + dr + l.mu[1] - v.mu[1],
        log(cL.x[2]) - _logsigmoid(-u[3]) + dr + l.mu[2] - v.mu[2]
    ]
    all(isfinite, raw) && isfinite(l.qp) && isfinite(v.qp) || return nothing
    sep2 = (log(etaL) - log(etaV))^2 + (cL.x[1] - y[1])^2
    sep2 > 1.0e-14 || return nothing
    # Deflation discourages convergence to the identical-phase continuum.
    factor = 1.0 + 1.0 / sep2
    f = raw .* factor
    all(isfinite, f) || return nothing
    (f=f, raw=raw, etaL=etaL, etaV=etaV, rhoL=rhoL, rhoV=rhoV,
     y=y, ctxV=cV, ZL=l.Z, ZV=v.Z, qpL=l.qp, qpV=v.qp, sep2=sep2)
end

function _newton_bubble(cL, seed)
    u = copy(seed)
    trial = _bubble_trial(cL, u)
    trial === nothing && return nothing
    for unused in 1:100
        nf = maximum(abs, trial.f)
        nf <= 1.0e-9 && return trial
        J = zeros(3, 3)
        for j in 1:3
            h = 2.0e-5 * (1.0 + abs(u[j]))
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            plus = _bubble_trial(cL, up)
            minus = _bubble_trial(cL, um)
            if plus !== nothing && minus !== nothing
                J[:, j] = (plus.f - minus.f) / (2.0 * h)
            elseif plus !== nothing
                J[:, j] = (plus.f - trial.f) / h
            elseif minus !== nothing
                J[:, j] = (trial.f - minus.f) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing

        accepted = false
        for damping in (0.0, 1.0e-6, 1.0e-3, 0.1)
            direction = try
                if damping == 0.0
                    -(J \ trial.f)
                else
                    scale = max(1.0, maximum(abs, J)^2)
                    -((transpose(J) * J + damping * scale * I) \
                      (transpose(J) * trial.f))
                end
            catch
                nothing
            end
            direction === nothing && continue
            all(isfinite, direction) || continue
            stepnorm = maximum(abs, direction)
            stepnorm > 5.0 && (direction .*= 5.0 / stepnorm)
            lambda = 1.0
            for unused_line in 1:22
                candidate_u = u + lambda * direction
                candidate = _bubble_trial(cL, candidate_u)
                if candidate !== nothing &&
                   maximum(abs, candidate.f) < (1.0 - 1.0e-4 * lambda) * nf
                    u = candidate_u
                    trial = candidate
                    accepted = true
                    break
                end
                lambda *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    maximum(abs, trial.f) <= 1.0e-8 ? trial : nothing
end

function _verify_bubble(cL, curveL, trial)
    trial === nothing && return nothing
    trial.qpL > 0.0 && trial.qpV > 0.0 || return nothing
    trial.sep2 > 1.0e-8 || return nothing
    PL = R * cL.T * trial.rhoL * trial.ZL
    PV = R * cL.T * trial.rhoV * trial.ZV
    all(isfinite, (PL, PV)) && PL > 0.0 && PV > 0.0 || return nothing
    abs(PL - PV) <= max(1.0e-5, 5.0e-8 * max(PL, PV)) || return nothing
    maximum(abs, trial.raw[2:3]) <= 5.0e-8 || return nothing
    P = 0.5 * (PL + PV)

    # Branch checks use each phase's composition, not molar-density ordering.
    rootsL = _density_roots(curveL, P)
    rootsV = _density_roots(_build_curve(trial.ctxV), P)
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing
    etaL, etaV = rootsL[end], rootsV[1]
    abs(etaL - trial.etaL) <= 5.0e-5 * max(etaL, 1.0e-8) || return nothing
    abs(etaV - trial.etaV) <= 5.0e-5 * max(etaV, 1.0e-8) || return nothing

    # Recompute chemical equilibrium after refinement at the common pressure.
    l = _chemical(cL, etaL)
    v = _chemical(trial.ctxV, etaV)
    l.qp > 0.0 && v.qp > 0.0 || return nothing
    dr = log(_molar_density(cL, etaL)) - log(_molar_density(trial.ctxV, etaV))
    residual = [log(cL.x[i]) - log(trial.y[i]) + dr + l.mu[i] - v.mu[i]
                for i in 1:2]
    maximum(abs, residual) <= 2.0e-7 || return nothing
    _bubble_result(P, trial.y, cL, etaL, trial.ctxV, etaV)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary vapor-liquid bubble point. Pure-fluid inputs and exact
binary endpoints use a pure saturation calculation. Returns converged=false
if no distinct, verified liquid/vapor solution is found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _parameters(x_liquid, m, sigma_A, epsilon_K, kij;
                       masses=molar_mass_g_mol)
    if p.n == 1 || any(iszero, x)
        active = argmax(x)
        sat = _pure_saturation(T, _submodel(p, active))
        sat === nothing &&
            return _bubble_failure(p.n, "no converged distinct pure saturation state")
        return _bubble_result(sat.P, x, sat.ctx, sat.etaL, sat.ctx, sat.etaV)
    end

    cL = _context(T, x, p)
    curveL = _build_curve(cL)
    curveL === nothing &&
        return _bubble_failure(2, "could not construct liquid pressure curve")
    seeds = Vector{Vector{Float64}}()

    # Pure-component saturation supplies a useful parameterized starting
    # estimate when both components are subcritical.
    sats = [_pure_saturation(T, _submodel(p, i)) for i in 1:2]
    if all(s -> s !== nothing, sats)
        P0 = x[1] * sats[1].P + x[2] * sats[2].P
        y0 = [x[1] * sats[1].P / P0, x[2] * sats[2].P / P0]
        if all(z -> 0.0 < z < 1.0, y0)
            cV = _context(T, y0, p)
            rootsL = _density_roots(curveL, P0)
            rootsV = _density_roots(_build_curve(cV), P0)
            if !isempty(rootsL) && !isempty(rootsV)
                push!(seeds, [_eta_coordinate(rootsL[end]),
                              _eta_coordinate(rootsV[1]),
                              log(y0[1]) - log(y0[2])])
            end
        end
    end

    base = log(x[1]) - log(x[2])
    bias = clamp(2.0 * (p.m[2] * p.epsilon[2] -
                        p.m[1] * p.epsilon[1]) / T, -12.0, 12.0)
    ws = unique(clamp.([base + bias, base + 6.0, base - 6.0,
                        base, base + bias + 3.0, base + bias - 3.0],
                       -680.0, 680.0))
    for w in ws, etaL in (0.45, 0.30, 0.60), etaV in (0.01, 0.08, 0.0001)
        push!(seeds, [_eta_coordinate(etaL), _eta_coordinate(etaV), w])
    end

    for seed in seeds
        trial = _newton_bubble(cL, seed)
        result = _verify_bubble(cL, curveL, trial)
        result !== nothing && return result
    end
    _bubble_failure(2, "no distinct vapor-liquid bubble point passed convergence checks")
end