function _failed_bubble(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

# Pure-fluid saturation also handles binary composition endpoints.
function _pure_saturation(q, segments=_topology(q))
    length(segments) >= 2 || return nothing
    vap = first(segments)
    liq = last(segments)
    lower = max(0.0, vap[3], liq[3])
    upper = min(vap[4], liq[4])
    upper > lower && upper > 0 || return nothing
    width = upper - lower
    plow = lower > 0 ? lower + 1e-10 * width : upper * 1e-18
    phigh = upper - 1e-10 * width
    0 < plow < phigh || return nothing

    function difference(logp)
        p = exp(logp)
        ev = _root_eta(q, p, vap[1], vap[2])
        el = _root_eta(q, p, liq[1], liq[2])
        isfinite(ev) && isfinite(el) && ev > 0 || return NaN
        v = _core(q, ev / q.veta)
        l = _core(q, el / q.veta)
        v.Z > 0 && l.Z > 0 || return NaN
        return l.a + l.Z - log(l.Z) - v.a - v.Z + log(v.Z)
    end

    lp = _bisect(difference, log(plow), log(phigh); ftol=2e-10)
    isfinite(lp) || return nothing
    p = exp(lp)
    ev = _root_eta(q, p, vap[1], vap[2])
    el = _root_eta(q, p, liq[1], liq[2])
    rv, rl = ev / q.veta, el / q.veta
    all(isfinite, (p, rv, rl)) && rl > rv * (1 + 1e-6) || return nothing
    abs(difference(lp)) <= 1e-7 || return nothing
    abs(_peta(q, ev) - p) <= max(2e-6, p * 2e-9) || return nothing
    abs(_peta(q, el) - p) <= max(2e-6, p * 2e-9) || return nothing
    return (P=p, rhoL=rl, rhoV=rv)
end

_sigmoid(t) = t >= 0 ? 1 / (1 + exp(-t)) : exp(t) / (1 + exp(t))

function _logsum2(a, b)
    c = max(a, b)
    return c + log(exp(a - c) + exp(b - c))
end

function _bubble_eval(qL, segmentsL, logp, logit)
    isfinite(logp) && isfinite(logit) || return nothing
    -690 < logp < 690 && abs(logit) < 32 || return nothing
    p = exp(logp)
    y1 = _sigmoid(logit)
    y = [y1, 1 - y1]
    rl = _roots(qL, p, segmentsL)
    isempty(rl) && return nothing
    qV = _prepare(qL.T, y, qL.m, qL.sigma, qL.epsilon, qL.kij)
    rv = _roots(qV, p)
    isempty(rv) && return nothing
    rhoL, rhoV = last(rl), first(rv)
    # Exclude the ubiquitous identical-phase solution.
    rhoL > rhoV * (1 + 1e-7) || return nothing
    _, _, lnL = _chemical(qL, rhoL)
    _, _, lnV = _chemical(qV, rhoV)
    f1 = log(qL.x[1]) + lnL[1] - log(y[1]) - lnV[1]
    f2 = log(qL.x[2]) + lnL[2] - log(y[2]) - lnV[2]
    isfinite(f1) && isfinite(f2) || return nothing
    return (f1=f1, f2=f2, P=p, y=y, rhoL=rhoL, rhoV=rhoV,
            lnL=lnL, lnV=lnV)
end

_merit(e) = max(abs(e.f1), abs(e.f2))

function _bubble_column(qL, segmentsL, u, v, base, which)
    h = 2e-4
    plus = which == 1 ? _bubble_eval(qL, segmentsL, u + h, v) :
                        _bubble_eval(qL, segmentsL, u, v + h)
    minus = which == 1 ? _bubble_eval(qL, segmentsL, u - h, v) :
                         _bubble_eval(qL, segmentsL, u, v - h)
    if plus !== nothing && minus !== nothing
        return ((plus.f1 - minus.f1) / (2h), (plus.f2 - minus.f2) / (2h))
    elseif plus !== nothing
        return ((plus.f1 - base.f1) / h, (plus.f2 - base.f2) / h)
    elseif minus !== nothing
        return ((base.f1 - minus.f1) / h, (base.f2 - minus.f2) / h)
    end
    return nothing
end

function _bubble_search(qL, segmentsL, u, v, current, du, dv)
    all(isfinite, (du, dv)) || return nothing
    scale = max(1.0, abs(du) / 2, abs(dv) / 4)
    du /= scale
    dv /= scale
    factor = 1.0
    for iteration in 1:13
        un, vn = u + factor * du, v + factor * dv
        trial = _bubble_eval(qL, segmentsL, un, vn)
        if trial !== nothing && _merit(trial) < _merit(current) * (1 - 1e-4 * factor)
            return (u=un, v=vn, state=trial)
        end
        factor /= 2
    end
    return nothing
end

function _bubble_newton(qL, segmentsL, u, v)
    current = _bubble_eval(qL, segmentsL, u, v)
    current === nothing && return nothing
    for iteration in 1:65
        if _merit(current) <= 2e-8
            current.rhoL > current.rhoV * (1 + 1e-5) || return nothing
            return current
        end
        col1 = _bubble_column(qL, segmentsL, u, v, current, 1)
        col2 = _bubble_column(qL, segmentsL, u, v, current, 2)
        accepted = nothing
        if col1 !== nothing && col2 !== nothing
            a, c = col1
            b, d = col2
            determinant = a * d - b * c
            if isfinite(determinant) && abs(determinant) > 1e-13
                du = (-d * current.f1 + b * current.f2) / determinant
                dv = (c * current.f1 - a * current.f2) / determinant
                accepted = _bubble_search(qL, segmentsL, u, v, current, du, dv)
            end
        end
        if accepted === nothing
            # Successive substitution supplies a fallback direction without
            # dividing by a nearly singular equilibrium Jacobian.
            w1 = log(qL.x[1]) + current.lnL[1] - current.lnV[1]
            w2 = log(qL.x[2]) + current.lnL[2] - current.lnV[2]
            du = _logsum2(w1, w2)
            dv = w1 - w2 - v
            accepted = _bubble_search(qL, segmentsL, u, v, current, du, dv)
        end
        accepted === nothing && return nothing
        u, v, current = accepted.u, accepted.v, accepted.state
    end
    return nothing
end

function _bubble_result(e)
    return (P_Pa=e.P, y_vapor=e.y,
            rho_liquid_mol_m3=e.rhoL, rho_vapor_mol_m3=e.rhoV,
            converged=true, fugacity_log_residual=_merit(e),
            message="converged")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble pressure and incipient vapor composition. Solves
both component fugacity equalities on mechanically stable density branches.
Pure composition endpoints are handled by a saturation calculation.
Returns converged=false if no distinct two-phase solution is resolved.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mm, ss, ee, kk = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two component entries"))
    _masses(molar_mass_g_mol, 2)
    qL = _prepare(T, x, mm, ss, ee, kk)
    segmentsL = _topology(qL)
    isempty(segmentsL) && return _failed_bubble("No liquid density branch was resolved")

    if x[1] == 0 || x[2] == 0
        sat = _pure_saturation(qL, segmentsL)
        sat === nothing && return _failed_bubble("No distinct pure-fluid saturation state")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
                converged=true, message="converged at pure composition endpoint")
    end

    seeds = Tuple{Float64,Float64}[]
    pure_pressures = fill(NaN, 2)
    for i in 1:2
        qp = _prepare(T, [1.0], [mm[i]], [ss[i]], [ee[i]], zeros(1, 1))
        sat = _pure_saturation(qp)
        if sat !== nothing
            pure_pressures[i] = sat.P
        end
    end
    if all(isfinite, pure_pressures)
        p = sum(x .* pure_pressures)
        logit = log(x[1] * pure_pressures[1]) - log(x[2] * pure_pressures[2])
        push!(seeds, (log(p), clamp(logit, -28.0, 28.0)))
    end

    # An ideal-vapor estimate from a dense liquid's component fugacities
    # remains useful when one pure component is supercritical.
    liquid_lower = max(0.0, last(segmentsL)[3])
    probe = max(qL.pref * 1e-8, liquid_lower * (1 + 1e-5))
    probes = Float64[probe]
    append!(probes, qL.pref .* [1e-6, 1e-5, 1e-4, 1e-3, 3e-3,
                               1e-2, 3e-2, 1e-1, 3e-1, 1.0])
    if liquid_lower > 0
        append!(probes, liquid_lower .* [1.001, 1.05, 1.3, 2.0])
    end

    for p in probes
        roots = _roots(qL, p, segmentsL)
        isempty(roots) && continue
        rho = last(roots)
        rho * qL.veta > 0.03 || continue
        _, _, lnL = _chemical(qL, rho)
        f1 = log(p) + log(x[1]) + lnL[1]
        f2 = log(p) + log(x[2]) + lnL[2]
        estimate = _logsum2(f1, f2)
        logit = clamp(f1 - f2, -28.0, 28.0)
        if isfinite(estimate) && abs(estimate) < 690
            push!(seeds, (estimate, logit))
        end
        push!(seeds, (log(p), logit))
    end

    # Each successful result must satisfy both fugacity equations and have
    # distinct densities; failure is never replaced by an identical phase.
    for (u, v) in seeds
        answer = _bubble_newton(qL, segmentsL, u, v)
        answer !== nothing && return _bubble_result(answer)
    end

    # Additional composition starts cover vapor enrichment in either component.
    for p in probes
        for v in (-3.0, 3.0)
            answer = _bubble_newton(qL, segmentsL, log(p), v)
            answer !== nothing && return _bubble_result(answer)
        end
    end
    return _failed_bubble("No distinct bubble point converged; the state may be outside the two-phase region")
end