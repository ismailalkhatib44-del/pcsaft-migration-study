function _failed_bubble(n, message)
    (P_Pa=NaN, y_vapor=fill(NaN, n),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, fugacity_residual=NaN, message=message)
end

function _single_component(p, i)
    (T=p.T, x=[1.0], m=[p.m[i]], sigma=[p.sigma[i]],
     epsilon=[p.epsilon[i]], kij=zeros(1, 1), mass=[p.mass[i]])
end

function _pure_pair(iso, P)
    ev = _phase_eta(iso, P, :vapor; strict=true)
    el = _phase_eta(iso, P, :liquid; strict=true)
    (ev === nothing || el === nothing) && return nothing
    el > ev * (1.0 + 1.0e-6) || return nothing
    g = _gibbs_reduced(iso.ctx, el) - _gibbs_reduced(iso.ctx, ev)
    isfinite(g) || return nothing
    (etaL=el, etaV=ev, residual=g)
end

# Pure saturation is found using equality of residual Gibbs energies.
# It supplies endpoint results and parameter-derived binary starting values.
function _pure_saturation(p)
    ctx = _context(p)
    iso = _isotherm(ctx)
    iso === nothing && return nothing
    length(iso.bounds) >= 4 || return nothing

    lower_bound = max(0.0, iso.pressures[end - 1])
    upper_bound = min(iso.pressures[2], iso.pressures[end])
    upper_bound > lower_bound && upper_bound > 0.0 || return nothing
    width = upper_bound - lower_bound
    upper = lower_bound + width * (1.0 - 1.0e-7)
    lower = lower_bound > 0.0 ?
            lower_bound + width * 1.0e-7 : upper * 0.01

    left = _pure_pair(iso, lower)
    right = _pure_pair(iso, upper)
    (left === nothing || right === nothing) && return nothing

    if lower_bound == 0.0
        for _ in 1:80
            left.residual >= 0.0 && break
            lower *= 0.01
            lower > 0.0 || return nothing
            left = _pure_pair(iso, lower)
            left === nothing && return nothing
        end
    end
    left.residual * right.residual <= 0.0 || return nothing

    lo, hi = log(lower), log(upper)
    bestP, best = abs(left.residual) < abs(right.residual) ?
                  (lower, left) : (upper, right)
    for _ in 1:85
        lp = lo + 0.5 * (hi - lo)
        P = exp(lp)
        pair = _pure_pair(iso, P)
        pair === nothing && return nothing
        if abs(pair.residual) < abs(best.residual)
            bestP, best = P, pair
        end
        abs(pair.residual) <= 2.0e-10 && break
        if signbit(pair.residual) == signbit(left.residual)
            lo, left = lp, pair
        else
            hi, right = lp, pair
        end
    end
    abs(best.residual) <= 1.0e-8 || return nothing
    (P=bestP, etaL=best.etaL, etaV=best.etaV,
     ctx=ctx, fugacity_residual=abs(best.residual))
end

function _logsum2(a, b)
    c = max(a, b)
    c + log(exp(a - c) + exp(b - c))
end

function _logistic_pair(q)
    if q >= 0.0
        e = exp(-q)
        [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(q)
        [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

# Use outer density branches for actual coexistence calculations.
# Packing fractions distinguish the dense and dilute branches across
# compositions. Molar-density ordering across different compositions is
# not imposed: chain lengths and molecular volumes can differ greatly.
function _bubble_evaluation(p, liquid_iso, lp, q)
    isfinite(lp) && isfinite(q) && -690.0 < lp < 690.0 &&
        -690.0 < q < 690.0 || return nothing
    P = exp(lp)
    y = _logistic_pair(q)
    el = _phase_eta(liquid_iso, P, :liquid; strict=true)
    el === nothing && return nothing

    pv = merge(p, (x=y,))
    cv = _context(pv)
    vapor_iso = _isotherm(cv)
    vapor_iso === nothing && return nothing
    ev = _phase_eta(vapor_iso, P, :vapor; strict=true)
    ev === nothing && return nothing
    el > ev * (1.0 + 1.0e-6) || return nothing

    liquid = _properties(p, el, liquid_iso.ctx)
    vapor = _properties(pv, ev, cv)
    (liquid === nothing || vapor === nothing) && return nothing
    abs(liquid.P_Pa - P) <= _pressure_tolerance(P) || return nothing
    abs(vapor.P_Pa - P) <= _pressure_tolerance(P) || return nothing

    r1 = log(p.x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1]
    r2 = log(p.x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
    isfinite(r1) && isfinite(r2) || return nothing
    (P=P, y=y, liquid=liquid, vapor=vapor, r=(r1, r2), lp=lp, q=q)
end

_residual_norm(ev) = max(abs(ev.r[1]), abs(ev.r[2]))

function _bubble_result(ev)
    (P_Pa=ev.P, y_vapor=copy(ev.y),
     rho_liquid_mol_m3=ev.liquid.rho_mol_m3,
     rho_vapor_mol_m3=ev.vapor.rho_mol_m3,
     converged=true, fugacity_residual=_residual_norm(ev),
     lnphi_liquid=copy(ev.liquid.lnphi),
     lnphi_vapor=copy(ev.vapor.lnphi),
     message="converged")
end

function _bubble_difference(p, iso, ev, coordinate)
    h = 2.0e-4
    plus = coordinate == 1 ?
           _bubble_evaluation(p, iso, ev.lp + h, ev.q) :
           _bubble_evaluation(p, iso, ev.lp, ev.q + h)
    minus = coordinate == 1 ?
            _bubble_evaluation(p, iso, ev.lp - h, ev.q) :
            _bubble_evaluation(p, iso, ev.lp, ev.q - h)
    if plus !== nothing && minus !== nothing
        return ((plus.r[1] - minus.r[1]) / (2h),
                (plus.r[2] - minus.r[2]) / (2h))
    elseif plus !== nothing
        return ((plus.r[1] - ev.r[1]) / h,
                (plus.r[2] - ev.r[2]) / h)
    elseif minus !== nothing
        return ((ev.r[1] - minus.r[1]) / h,
                (ev.r[2] - minus.r[2]) / h)
    end
    nothing
end

function _newton_bubble(p, iso, lp, q)
    ev = _bubble_evaluation(p, iso, lp, q)
    ev === nothing && return nothing
    for _ in 1:40
        err = _residual_norm(ev)
        err <= 1.0e-8 && return ev
        col1 = _bubble_difference(p, iso, ev, 1)
        col2 = _bubble_difference(p, iso, ev, 2)
        (col1 === nothing || col2 === nothing) && return nothing
        a, c = col1
        b, d = col2
        determinant = a * d - b * c
        scale_det = max(abs(a * d), abs(b * c), 1.0e-12)
        isfinite(determinant) && abs(determinant) > 1.0e-12 * scale_det ||
            return nothing

        dl = (-d * ev.r[1] + b * ev.r[2]) / determinant
        dq = (c * ev.r[1] - a * ev.r[2]) / determinant
        all(isfinite, (dl, dq)) || return nothing
        scale = max(1.0, abs(dl) / 2.0, abs(dq) / 3.0)
        dl /= scale
        dq /= scale

        accepted = nothing
        step = 1.0
        for _ in 1:15
            candidate = _bubble_evaluation(
                p, iso, ev.lp + step * dl, ev.q + step * dq)
            if candidate !== nothing &&
               _residual_norm(candidate) < err * (1.0 - 1.0e-4 * step)
                accepted = candidate
                break
            end
            step *= 0.5
        end
        accepted === nothing && return nothing
        ev = accepted
    end
    _residual_norm(ev) <= 1.0e-8 ? ev : nothing
end

# At fixed pressure, normalize x*phi_liquid/phi_vapor to obtain the
# incipient vapor composition. The remaining scalar residual is log(sum).
function _vapor_trial(p, iso, lp, q0)
    q = q0
    for _ in 1:60
        ev = _bubble_evaluation(p, iso, lp, q)
        ev === nothing && return nothing
        w1 = log(p.x[1]) + ev.liquid.lnphi[1] - ev.vapor.lnphi[1]
        w2 = log(p.x[2]) + ev.liquid.lnphi[2] - ev.vapor.lnphi[2]
        qnext = w1 - w2
        residual = _logsum2(w1, w2)
        all(isfinite, (qnext, residual)) || return nothing
        if abs(qnext - q) <= 2.0e-9
            return (ev=ev, lp=lp, q=q, residual=residual)
        end
        q = 0.4 * q + 0.6 * clamp(qnext, -680.0, 680.0)
    end
    nothing
end

function _refine_bubble(p, iso, left, right)
    lo, hi = left.lp, right.lp
    for _ in 1:65
        lp = lo + 0.5 * (hi - lo)
        q = 0.5 * (left.q + right.q)
        trial = _vapor_trial(p, iso, lp, q)
        if trial === nothing
            return _newton_bubble(p, iso, lp, q)
        end
        if _residual_norm(trial.ev) <= 1.0e-8
            return trial.ev
        end
        if signbit(trial.residual) == signbit(left.residual)
            lo, left = lp, trial
        else
            hi, right = lp, trial
        end
    end
    _newton_bubble(p, iso, 0.5 * (lo + hi), 0.5 * (left.q + right.q))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from component fugacity equality. Pure
endpoints, and a one-component input, use a pure saturation calculation.
No reference-case identifiers or thermodynamic lookup tables are used.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    p = _parameters(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                    masses=molar_mass_g_mol)
    n = length(p.x)
    active = findall(z -> z > 0.0, p.x)
    if length(active) == 1
        pure = _single_component(p, active[1])
        sat = _pure_saturation(pure)
        sat === nothing &&
            return _failed_bubble(n, "no converged distinct pure-fluid saturation pair")
        conversion = NUMBER_DENSITY_FACTOR * sat.ctx.c[4]
        return (P_Pa=sat.P, y_vapor=copy(p.x),
                rho_liquid_mol_m3=sat.etaL / conversion,
                rho_vapor_mol_m3=sat.etaV / conversion,
                converged=true, fugacity_residual=sat.fugacity_residual,
                message="converged pure-component limit")
    end

    liquid_iso = _isotherm(_context(p))
    liquid_iso === nothing &&
        return _failed_bubble(n, "nonfinite liquid isotherm")

    # Parameter-derived starting pressures. Where pure saturation does
    # not exist, the molecular pressure scale is used only as a seed.
    log_estimates = Float64[]
    for i in 1:2
        pure = _single_component(p, i)
        sat = _pure_saturation(pure)
        if sat !== nothing
            push!(log_estimates, log(sat.P))
        else
            cp = _context(pure)
            scale = 0.03 * R * p.T /
                    (NUMBER_DENSITY_FACTOR * cp.c[4])
            estimate = log(scale) +
                       clamp(3.5 - 3.0 * p.m[i] * p.epsilon[i] / p.T,
                             -400.0, 100.0)
            push!(log_estimates, estimate)
        end
    end

    w1 = log(p.x[1]) + log_estimates[1]
    w2 = log(p.x[2]) + log_estimates[2]
    lp0 = _logsum2(w1, w2)
    q0 = clamp(w1 - w2, -670.0, 670.0)
    qx = log(p.x[1]) - log(p.x[2])
    starts = (
        (lp0, q0), (lp0 - 1.5, q0), (lp0 + 1.5, q0),
        (lp0, qx), (lp0 - 4.0, q0), (lp0 + 3.0, q0)
    )
    for (lp, q) in starts
        ev = _newton_bubble(p, liquid_iso, lp, q)
        ev === nothing || return _bubble_result(ev)
    end

    maxpressure = maximum(liquid_iso.pressures)
    maxpressure > 0.0 ||
        return _failed_bubble(n, "no positive-pressure liquid branch")
    lower = max(-680.0, lp0 - 16.0)
    upper = min(680.0, lp0 + 10.0, log(maxpressure) - 1.0e-6)
    upper > lower ||
        return _failed_bubble(n, "no accessible bubble pressure interval")
    trials = collect(range(lower, upper; length=65))
    if lower < lp0 < upper
        push!(trials, lp0)
    end
    for pressure in liquid_iso.pressures
        if pressure > 0.0
            for factor in (0.9, 0.999, 1.001, 1.1)
                lp = log(pressure * factor)
                lower < lp < upper && push!(trials, lp)
            end
        end
    end
    sort!(unique!(trials))

    previous = nothing
    warmq = q0
    for lp in trials
        trial = _vapor_trial(p, liquid_iso, lp, warmq)
        if trial === nothing && warmq != q0
            trial = _vapor_trial(p, liquid_iso, lp, q0)
        end
        if trial === nothing
            previous = nothing
            warmq = q0
            continue
        end
        warmq = trial.q
        if _residual_norm(trial.ev) <= 1.0e-8
            return _bubble_result(trial.ev)
        end
        if abs(trial.residual) < 0.7
            ev = _newton_bubble(p, liquid_iso, lp, trial.q)
            ev === nothing || return _bubble_result(ev)
        end
        if previous !== nothing &&
           signbit(previous.residual) != signbit(trial.residual)
            ev = _refine_bubble(p, liquid_iso, previous, trial)
            ev === nothing || return _bubble_result(ev)
        end
        previous = trial
    end

    _failed_bubble(n, "no distinct converged vapor-liquid bubble point was found")
end