function _failed_bubble(message)
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message=message,
    )
end

# Pure-component coexistence supplies endpoint solutions and initial estimates.
# The calculation is parameter based, including when a component is absent.
function _satgap(T, P, ctx, spins)
    roots = _density_roots(T, P, ctx; spins=spins)
    length(roots) >= 2 || return nothing
    vapor = first(roots)
    liquid = last(roots)
    liquid.rho > vapor.rho * (1.0 + 1.0e-5) || return nothing
    # Difference of Gibbs energies with log(P) canceled analytically. This is
    # well conditioned even when liquid Z is extremely small.
    gap = liquid.a - vapor.a +
          P / (R * T) * (1.0 / liquid.rho - 1.0 / vapor.rho) +
          log(liquid.rho / vapor.rho)
    isfinite(gap) || return nothing
    return (P=P, gap=gap, liquid=liquid, vapor=vapor)
end

function _pure_saturation(T, p, component)
    x = zeros(length(p.m))
    x[component] = 1.0
    ctx = _check_context(_context(T, x, p))
    spins = _spinodals(T, ctx)
    length(spins) >= 2 || return nothing
    pmax = _at_eta(first(spins), T, ctx).p
    pmin = _at_eta(last(spins), T, ctx).p
    (isfinite(pmax) && isfinite(pmin) && pmax > 0.0 && pmin < pmax) ||
        return nothing

    hi = pmax * (1.0 - 1.0e-10)
    lo = pmin > 0.0 ?
         pmin + max(abs(pmin), pmax) * 1.0e-10 :
         pmax * 1.0e-12
    0.0 < lo < hi || return nothing
    pressures = [exp(q) for q in range(log(lo), stop=log(hi), length=65)]
    previous = nothing
    bracket = nothing
    for P in pressures
        current = _satgap(T, P, ctx, spins)
        current === nothing && continue
        if abs(current.gap) < 1.0e-10
            return current
        end
        if previous !== nothing && _signchange(previous.gap, current.gap)
            bracket = (previous, current)
            break
        end
        previous = current
    end
    bracket === nothing && return nothing
    left, right = bracket
    best = abs(left.gap) < abs(right.gap) ? left : right
    for iteration in 1:85
        midP = exp((log(left.P) + log(right.P)) / 2.0)
        current = _satgap(T, midP, ctx, spins)
        current === nothing && return nothing
        abs(current.gap) < abs(best.gap) && (best = current)
        abs(current.gap) < 2.0e-10 && return current
        if _signchange(left.gap, current.gap)
            right = current
        else
            left = current
        end
        abs(log(right.P / left.P)) < 2.0e-12 && break
    end
    return abs(best.gap) < 1.0e-7 ? best : nothing
end

# Stable logistic evaluation retains the small component explicitly.
function _fractions(t)
    if t >= 0.0
        e = exp(-t)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(t)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _logfractions(t)
    if t >= 0.0
        l = log1p(exp(-t))
        return [-l, -t - l]
    else
        l = log1p(exp(t))
        return [t - l, -l]
    end
end

# Unknowns are log(rhoL), log(rhoV), and log(y1/y2).
# Equality of chemical potentials is expressed using rho*x*exp(mu_res).
# This avoids log(Z) and permits negative trial pressures during iteration.
function _bubble_evaluation(u, T, x, p, ctxL)
    all(isfinite, u) || return nothing
    (abs(u[1]) < 700.0 && abs(u[2]) < 700.0 && abs(u[3]) < 700.0) ||
        return nothing
    rhoL = exp(u[1])
    rhoV = exp(u[2])
    rhoL > rhoV * (1.0 + 1.0e-7) || return nothing
    y = _fractions(u[3])
    ly = _logfractions(u[3])
    ctxV = _context(T, y, p)
    (0.0 < rhoL * ctxL.pack < ETA_SEARCH_MAX &&
     0.0 < rhoV * ctxV.pack < ETA_SEARCH_MAX) || return nothing

    eL, muL = _chemical(rhoL, T, x, p, ctxL)
    eV, muV = _chemical(rhoV, T, y, p, ctxV)
    residual = [
        (eL.p - eV.p) / (R * T * rhoV),
        log(x[1]) + u[1] + muL[1] - ly[1] - u[2] - muV[1],
        log(x[2]) + u[1] + muL[2] - ly[2] - u[2] - muV[2],
    ]
    all(isfinite, residual) || return nothing
    return (
        F=residual, y=y, rhoL=rhoL, rhoV=rhoV,
        eL=eL, eV=eV, muL=muL, muV=muV, ctxV=ctxV,
    )
end

function _bubble_step(u, step, current, T, x, p, ctxL)
    all(isfinite, step) || return nothing
    direction = copy(step)
    magnitude = maximum(abs, direction)
    magnitude > 2.5 && (direction .*= 2.5 / magnitude)
    merit = sum(abs2, current.F)
    alpha = 1.0
    for trial in 1:22
        candidate_u = u .+ alpha .* direction
        candidate = _bubble_evaluation(candidate_u, T, x, p, ctxL)
        if candidate !== nothing &&
           sum(abs2, candidate.F) < merit * (1.0 - 1.0e-4 * alpha)
            return (candidate_u, candidate)
        end
        alpha *= 0.5
    end
    return nothing
end

function _bubble_newton(start, T, x, p, ctxL)
    u = copy(start)
    current = _bubble_evaluation(u, T, x, p, ctxL)
    current === nothing && return nothing
    for iteration in 1:85
        if maximum(abs, current.F) < 2.0e-9
            if current.eL.p > 0.0 && current.eV.p > 0.0 &&
               current.eL.dp > 0.0 && current.eV.dp > 0.0 &&
               current.rhoL > current.rhoV * (1.0 + 1.0e-5)
                return current
            end
            return nothing
        end

        jac = zeros(3, 3)
        for j in 1:3
            h = 1.0e-5
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            fp = _bubble_evaluation(up, T, x, p, ctxL)
            fm = _bubble_evaluation(um, T, x, p, ctxL)
            if fp !== nothing && fm !== nothing
                jac[:, j] = (fp.F .- fm.F) ./ (2.0 * h)
            elseif fp !== nothing
                jac[:, j] = (fp.F .- current.F) ./ h
            elseif fm !== nothing
                jac[:, j] = (current.F .- fm.F) ./ h
            else
                return nothing
            end
        end
        all(isfinite, jac) || return nothing
        step = try
            -(jac \ current.F)
        catch
            fill(NaN, 3)
        end
        accepted = _bubble_step(u, step, current, T, x, p, ctxL)

        if accepted === nothing
            hessian = transpose(jac) * jac
            gradient = transpose(jac) * current.F
            for damping in (1.0e-8, 1.0e-5, 1.0e-2, 1.0, 100.0)
                regularized = copy(hessian)
                for j in 1:3
                    regularized[j, j] += damping * max(hessian[j, j], 1.0)
                end
                step = try
                    -(regularized \ gradient)
                catch
                    fill(NaN, 3)
                end
                accepted = _bubble_step(u, step, current, T, x, p, ctxL)
                accepted !== nothing && break
            end
        end
        accepted === nothing && return nothing
        u, current = accepted
    end
    return nothing
end

function _checked_bubble(candidate, T, x, p, ctxL, spinsL)
    candidate === nothing && return nothing
    P = (candidate.eL.p + candidate.eV.p) / 2.0
    (isfinite(P) && P > 0.0) || return nothing
    abs(candidate.eL.p - candidate.eV.p) <= max(2.0e-5, 2.0e-8 * P) ||
        return nothing

    rootsL = _density_roots(T, P, ctxL; spins=spinsL)
    rootsV = _density_roots(T, P, candidate.ctxV)
    (isempty(rootsL) || isempty(rootsV)) && return nothing
    # Exclude internal EOS branches and the ubiquitous same-phase solution.
    abs(last(rootsL).rho / candidate.rhoL - 1.0) < 2.0e-6 ||
        return nothing
    abs(first(rootsV).rho / candidate.rhoV - 1.0) < 2.0e-6 ||
        return nothing
    candidate.rhoL > candidate.rhoV * (1.0 + 1.0e-5) || return nothing

    logfL = [log(x[i]) + candidate.muL[i] - log(candidate.eL.z)
             for i in 1:2]
    logfV = [log(candidate.y[i]) + candidate.muV[i] - log(candidate.eV.z)
             for i in 1:2]
    fugacity_error = maximum(abs, logfL .- logfV)
    fugacity_error < 1.0e-7 || return nothing
    return (
        P_Pa=P,
        y_vapor=candidate.y ./ sum(candidate.y),
        rho_liquid_mol_m3=candidate.rhoL,
        rho_vapor_mol_m3=candidate.rhoV,
        converged=true,
        fugacity_log_residual=fugacity_error,
        pressure_residual_Pa=candidate.eL.p - candidate.eV.p,
        message="distinct mechanically stable liquid and vapor roots converged",
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute isothermal binary liquid-vapor coexistence at a specified liquid
composition. Pure endpoints are supported. A failed search, a critical
coalescence, or the absence of distinct phases returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    length(p.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)
    ctxL = _check_context(_context(T, x, p))

    if x[1] == 0.0 || x[2] == 0.0
        component = x[1] == 0.0 ? 2 : 1
        saturation = _pure_saturation(T, p, component)
        saturation === nothing &&
            return _failed_bubble("no distinct pure-endpoint coexistence was resolved")
        return (
            P_Pa=saturation.P,
            y_vapor=copy(x),
            rho_liquid_mol_m3=saturation.liquid.rho,
            rho_vapor_mol_m3=saturation.vapor.rho,
            converged=true,
            fugacity_log_residual=abs(saturation.gap),
            message="pure-endpoint saturation converged",
        )
    end

    spinsL = _spinodals(T, ctxL)
    estimates = zeros(2)
    for i in 1:2
        saturation = _pure_saturation(T, p, i)
        if saturation !== nothing
            estimates[i] = saturation.P
        else
            purex = zeros(2)
            purex[i] = 1.0
            purectx = _context(T, purex, p)
            # Initialization scale only; never used as an EOS contribution.
            estimates[i] = 0.06 * R * T / purectx.pack
        end
    end
    P0 = sum(x .* estimates)
    y0 = x .* estimates ./ P0
    t0 = log(y0[1]) - log(y0[2])
    starts = Vector{Float64}[]

    function add_start(rhoL, rhoV, t)
        (isfinite(rhoL) && isfinite(rhoV) && isfinite(t) &&
         rhoL > 0.0 && rhoV > 0.0 && abs(t) < 690.0) || return
        yy = _fractions(t)
        cv = _context(T, yy, p)
        rhoV = min(rhoV, 0.8 * rhoL, 0.9 * ETA_SEARCH_MAX / cv.pack)
        (rhoL * ctxL.pack < ETA_SEARCH_MAX && rhoV > 0.0) || return
        push!(starts, [log(rhoL), log(rhoV), t])
        return
    end

    roots0 = _density_roots(T, P0, ctxL; spins=spinsL)
    rhoL0 = isempty(roots0) ? 0.43 / ctxL.pack : last(roots0).rho
    cv0 = _context(T, y0, p)
    vapor_roots0 = _density_roots(T, P0, cv0)
    rhoV0 = isempty(vapor_roots0) ? P0 / (R * T) : first(vapor_roots0).rho
    add_start(rhoL0, rhoV0, t0)
    add_start(0.43 / ctxL.pack, P0 / (R * T), t0)

    # Dense-liquid chemical potentials yield an ideal-vapor estimate of both
    # composition and density; this is particularly useful at low pressures.
    for eta in (0.25, 0.38, 0.49, 0.59)
        rhoL = eta / ctxL.pack
        _, mu = _chemical(rhoL, T, x, p, ctxL)
        partial = [log(rhoL) + log(x[i]) + mu[i] for i in 1:2]
        if all(isfinite, partial)
            top = max(partial[1], partial[2])
            logrhoV = top + log(exp(partial[1] - top) + exp(partial[2] - top))
            rhoV = exp(clamp(logrhoV, -650.0, log(0.7 * rhoL)))
            add_start(rhoL, rhoV, partial[1] - partial[2])
        end
    end

    if length(spinsL) >= 2
        rhoL = min(last(spinsL) * 1.1, 0.65) / ctxL.pack
        rhoV = first(spinsL) * 0.5 / ctxL.pack
        add_start(rhoL, rhoV, t0)
    end

    # Multiple starts address asymmetric mixtures and solutes above their pure
    # critical temperature. Every accepted result must satisfy the full EOS.
    for eta in (0.32, 0.46, 0.58)
        rhoL = eta / ctxL.pack
        for t in (t0, -8.0, -3.0, 0.0, 3.0, 8.0)
            rhoV = min(P0 / (R * T), 0.10 * rhoL)
            add_start(rhoL, rhoV, t)
        end
    end

    for start in starts
        candidate = _bubble_newton(start, T, x, p, ctxL)
        result = _checked_bubble(candidate, T, x, p, ctxL, spinsL)
        result !== nothing && return result
    end
    return _failed_bubble(
        "no distinct liquid-vapor solution passed pressure, fugacity, and branch checks",
    )
end