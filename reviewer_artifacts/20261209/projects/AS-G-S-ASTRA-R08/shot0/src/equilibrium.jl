# Included inside module PCSAFT.

function _saturation_eval(c, turns, logpressure)
    pressure = exp(logpressure)
    roots = _roots(c, pressure, turns)
    length(roots) >= 2 || return nothing
    ev, el = first(roots), last(roots)
    el > ev * (1.0 + 1.0e-6) || return nothing
    f = _gibbs_reduced(el, c) - _gibbs_reduced(ev, c)
    isfinite(f) || return nothing
    return (f=f, P=pressure, eta_liquid=el, eta_vapor=ev)
end

# Pure-component saturation is also used to initialize the binary solver.
# It is calculated from this EOS, without a vapor-pressure correlation.
function _saturation(c)
    turns = _stationary(c)
    length(turns) >= 2 || return nothing
    turning_pressures = [_mechanical(e, c).P for e in turns]
    upper = maximum(turning_pressures)
    upper > 0.0 || return nothing
    lower = max(minimum(turning_pressures), upper * 1.0e-14)
    lower = max(lower * (1.0 + 1.0e-9), 1.0e-10)
    upper *= 1.0 - 1.0e-9
    lower < upper || return nothing

    previous = nothing
    previous_u = NaN
    for u in range(log(lower), log(upper), length=100)
        current = _saturation_eval(c, turns, u)
        if current === nothing
            previous = nothing
            continue
        end
        if abs(current.f) < 1.0e-10
            return current
        end
        if previous !== nothing && signbit(previous.f) != signbit(current.f)
            lo, hi = previous_u, u
            flo = previous.f
            best = abs(previous.f) < abs(current.f) ? previous : current
            for iteration in 1:85
                mid = (lo + hi) / 2.0
                trial = _saturation_eval(c, turns, mid)
                trial === nothing && return nothing
                if abs(trial.f) < abs(best.f)
                    best = trial
                end
                abs(trial.f) < 1.0e-10 && return trial
                if signbit(trial.f) != signbit(flo)
                    hi = mid
                else
                    lo = mid
                    flo = trial.f
                end
                hi - lo < 2.0e-12 && break
            end
            return abs(best.f) < 1.0e-7 ? best : nothing
        end
        previous, previous_u = current, u
    end
    return nothing
end

function _binary_composition(logratio)
    if logratio >= 0.0
        second = 1.0 / (1.0 + exp(logratio))
        return [1.0 - second, second]
    else
        first = 1.0 / (1.0 + exp(-logratio))
        return [first, 1.0 - first]
    end
end

function _logsum2(a, b)
    largest = max(a, b)
    return largest + log(exp(a - largest) + exp(b - largest))
end

_bubble_norm(result) = max(abs(result.residual[1]), abs(result.residual[2]))

function _bubble_eval(ctx, u, w)
    isfinite(u) && isfinite(w) || return nothing
    ctx.umin <= u <= ctx.umax || return nothing
    abs(w) <= 65.0 || return nothing
    pressure = exp(u)
    y = _binary_composition(w)
    liquid_roots = _roots(ctx.cL, pressure, ctx.turnsL)
    isempty(liquid_roots) && return nothing
    etaL = last(liquid_roots)
    vV = merge(ctx.v, (x=y,))
    cV = _prepare(vV)
    vapor_roots = _roots(cV, pressure)
    isempty(vapor_roots) && return nothing
    etaV = first(vapor_roots)
    rhoL = etaL / (NUMBER_DENSITY_FACTOR * ctx.cL.q3)
    rhoV = etaV / (NUMBER_DENSITY_FACTOR * cV.q3)

    # Exclude the homogeneous fixed point of the fugacity equations.
    rhoL > rhoV * (1.0 + 1.0e-8) || return nothing
    lpL = _lnphi(ctx.v, etaL, ctx.cL)
    lpV = _lnphi(vV, etaV, cV)
    all(isfinite, lpL) && all(isfinite, lpV) || return nothing
    residual = (log(ctx.v.x[1]) + lpL[1] - log(y[1]) - lpV[1],
                log(ctx.v.x[2]) + lpL[2] - log(y[2]) - lpV[2])
    return (P=pressure, y=y, rhoL=rhoL, rhoV=rhoV, etaL=etaL,
            etaV=etaV, residual=residual, lpL=lpL, lpV=lpV)
end

function _bubble_column(ctx, u, w, current, coordinate)
    h = 2.0e-4
    plus = coordinate == 1 ? _bubble_eval(ctx, u + h, w) :
                             _bubble_eval(ctx, u, w + h)
    minus = coordinate == 1 ? _bubble_eval(ctx, u - h, w) :
                              _bubble_eval(ctx, u, w - h)
    if plus !== nothing && minus !== nothing
        return ((plus.residual[1] - minus.residual[1]) / (2.0 * h),
                (plus.residual[2] - minus.residual[2]) / (2.0 * h))
    elseif plus !== nothing
        return ((plus.residual[1] - current.residual[1]) / h,
                (plus.residual[2] - current.residual[2]) / h)
    elseif minus !== nothing
        return ((current.residual[1] - minus.residual[1]) / h,
                (current.residual[2] - minus.residual[2]) / h)
    end
    return nothing
end

function _bubble_linesearch(ctx, u, w, current, du, dw)
    scale = max(1.0, abs(du) / 1.5, abs(dw) / 3.0)
    du, dw = du / scale, dw / scale
    oldnorm = _bubble_norm(current)
    alpha = 1.0
    for trial_number in 1:15
        unew = u + alpha * du
        wnew = w + alpha * dw
        candidate = _bubble_eval(ctx, unew, wnew)
        if candidate !== nothing &&
           _bubble_norm(candidate) < oldnorm * (1.0 - 1.0e-4 * alpha)
            return (u=unew, w=wnew, result=candidate)
        end
        alpha *= 0.5
    end
    return nothing
end

function _bubble_newton(ctx, initial_u, initial_w)
    u = clamp(initial_u, ctx.umin + 1.0e-8, ctx.umax - 1.0e-8)
    w = clamp(initial_w, -60.0, 60.0)
    current = _bubble_eval(ctx, u, w)
    current === nothing && return nothing

    for iteration in 1:65
        if _bubble_norm(current) < 2.0e-8 &&
           current.rhoL > current.rhoV * (1.0 + 1.0e-6)
            return merge(current, (iterations=iteration,))
        end
        col1 = _bubble_column(ctx, u, w, current, 1)
        col2 = _bubble_column(ctx, u, w, current, 2)
        accepted = nothing
        if col1 !== nothing && col2 !== nothing
            j11, j21 = col1
            j12, j22 = col2
            determinant = j11 * j22 - j12 * j21
            if isfinite(determinant) && abs(determinant) > 1.0e-13
                r1, r2 = current.residual
                du = (-j22 * r1 + j12 * r2) / determinant
                dw = (j21 * r1 - j11 * r2) / determinant
                if isfinite(du) && isfinite(dw)
                    accepted = _bubble_linesearch(ctx, u, w, current, du, dw)
                end
            end
        end

        # Damped successive substitution supplies a fallback when the
        # finite-difference Jacobian is ill-conditioned.
        if accepted === nothing
            a = log(current.y[1]) + current.residual[1]
            b = log(current.y[2]) + current.residual[2]
            du = _logsum2(a, b)
            dw = a - b - w
            accepted = _bubble_linesearch(ctx, u, w, current, du, dw)
        end
        accepted === nothing && return nothing
        u, w, current = accepted.u, accepted.w, accepted.result
    end
    return nothing
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point using equality of component
fugacities. Returns converged=false if a separated liquid/vapor solution
cannot be found. Pure endpoints are handled by EOS saturation calculations.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    v = _validate(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                  mass=molar_mass_g_mol)
    length(v.x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    if any(==(0.0), v.x)
        active = argmax(v.x)
        pure = _validate(v.T, [1.0], [v.m[active]], [v.sigma[active]],
                         [v.epsilon[active]], zeros(1, 1);
                         mass=[v.mass[active]])
        c = _prepare(pure)
        sat = _saturation(c)
        sat === nothing &&
            return _bubble_failure("no distinct pure-component saturation state found")
        return (P_Pa=sat.P, y_vapor=copy(v.x),
                rho_liquid_mol_m3=sat.eta_liquid / (NUMBER_DENSITY_FACTOR * c.q3),
                rho_vapor_mol_m3=sat.eta_vapor / (NUMBER_DENSITY_FACTOR * c.q3),
                converged=true, fugacity_residual=[sat.f, sat.f],
                message="pure endpoint saturation")
    end

    cL = _prepare(v)
    turnsL = _stationary(cL)
    ctx = (v=v, cL=cL, turnsL=turnsL,
           umin=-35.0, umax=log(cL.scale) + 5.0)
    seeds = Tuple{Float64, Float64}[]
    estimated_pressures = zeros(2)

    for i in 1:2
        pure = _validate(v.T, [1.0], [v.m[i]], [v.sigma[i]],
                         [v.epsilon[i]], zeros(1, 1))
        cp = _prepare(pure)
        sat = _saturation(cp)
        estimated_pressures[i] = sat === nothing ? 0.02 * cp.scale : sat.P
    end
    weights = v.x .* estimated_pressures
    estimated_pressure = sum(weights)
    estimated_logratio = log(weights[1]) - log(weights[2])
    push!(seeds, (log(estimated_pressure), estimated_logratio))

    # At a trial pressure, liquid fugacities provide an ideal-vapor
    # estimate of both bubble pressure and vapor composition. Multiple
    # trial pressures also cover systems containing a supercritical solute.
    trials = vcat(cL.scale .* [1.0e-6, 1.0e-4, 0.003, 0.03, 0.15],
                  [estimated_pressure])
    for trial_pressure in trials
        roots = _roots(cL, trial_pressure, turnsL)
        isempty(roots) && continue
        lp = _lnphi(v, last(roots), cL)
        all(isfinite, lp) || continue
        a = log(v.x[1]) + lp[1]
        b = log(v.x[2]) + lp[2]
        u = log(trial_pressure) + _logsum2(a, b)
        w = a - b
        isfinite(u) && isfinite(w) || continue
        push!(seeds, (u, w))
        push!(seeds, (log(trial_pressure), w))
    end

    for factor in (0.1, 1.0, 10.0)
        for y1 in (0.05, 0.5, 0.95)
            push!(seeds, (log(estimated_pressure * factor), log(y1 / (1.0 - y1))))
        end
    end

    for (u, w) in seeds
        result = _bubble_newton(ctx, u, w)
        result === nothing && continue
        return (P_Pa=result.P, y_vapor=result.y,
                rho_liquid_mol_m3=result.rhoL,
                rho_vapor_mol_m3=result.rhoV,
                converged=true, iterations=result.iterations,
                lnphi_liquid=result.lpL, lnphi_vapor=result.lpV,
                fugacity_residual=collect(result.residual),
                message="converged separated liquid/vapor fugacity equality")
    end
    return _bubble_failure("no separated bubble solution converged; the state may be outside the two-phase region")
end