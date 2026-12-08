# Isothermal bubble calculation. Pressure is represented internally
# by b = P/(RT). For each trial pressure solve the vapor composition
# stationarity equation, then close the remaining fugacity residual.

@inline function _logsum2(a, b)
    hi = max(a, b)
    return hi + log1p(exp(min(a, b) - hi))
end

# Construct both fractions independently to retain a small minority
# fraction even when the majority fraction rounds to one.
@inline function _logistic_pair(t)
    if t >= 0.0
        q = exp(-t)
        return (1 / (1 + q), q / (1 + q))
    else
        q = exp(t)
        return (q / (1 + q), 1 / (1 + q))
    end
end

# These are log(f_i / (RT*x_i)), expressed using the numerical SI
# value of molar density. Only differences of logarithms are used.
# The expression stays well conditioned at small liquid Z.
function _log_factors(f, T, x, c, eta, b)
    rho = eta / c.v
    z = b / rho
    delta = _composition_derivative(f, T, x, rho)
    common = log(rho) + _ares(c, eta) + (z - 1)
    return (common + x[2] * delta, common - x[1] * delta, delta)
end

function _liquid_activities(f, T, x, c, eta, b)
    u1, u2, delta = _log_factors(f, T, x, c, eta, b)
    l1 = x[1] == 0.0 ? -Inf : log(x[1]) + u1
    l2 = x[2] == 0.0 ? -Inf : log(x[2]) + u2
    return l1, l2, delta
end

# At fixed b, solve log(y1/y2) = log(fL1/fL2) - (uV1-uV2).
# A safeguarded secant acceleration is used on the log ratio.
function _bubble_trial(f, T, x, cl, branch, b, seed)
    b > 0.0 && isfinite(b) || return nothing
    el = _invert(cl, branch, b)
    el === nothing && return nothing
    el > 0.0 || return nothing
    rl = el / cl.v
    l1, l2, _ = _liquid_activities(f, T, x, cl, el, b)
    ideal = l1 - l2
    endpoint = x[1] == 0.0 || x[2] == 0.0
    t = (seed === nothing || endpoint) ? ideal : seed
    (!endpoint && !isfinite(t)) && return nothing

    oldt = 0.0
    oldr = 0.0
    for iteration in 1:60
        y = endpoint ? x : _logistic_pair(t)
        cv = _coefficients(f, T, y)
        vaporbranches = _branches(cv)
        isempty(vaporbranches) && return nothing
        ev = _invert(cv, first(vaporbranches), b)
        ev === nothing && return nothing
        ev > 0.0 || return nothing

        rv = ev / cv.v
        v1, v2, dv = _log_factors(f, T, y, cv, ev, b)
        all(isfinite, (rv, v1, v2, dv)) || return nothing
        r = endpoint ? 0.0 : ideal - dv - t

        if abs(r) <= 3.0e-12
            gap = 1 - rv / rl
            # Exclude the ubiquitous identical-phase solution.
            gap > 1.0e-5 || return nothing
            F = _logsum2(l1 - v1, l2 - v2)
            isfinite(F) || return nothing
            return (b=b, F=F, t=t, y=y, rl=rl, rv=rv,
                    zl=b / rl, zv=b / rv, gap=gap)
        end

        step = r
        if iteration > 1 && abs(r - oldr) > 1.0e-14
            scale = (oldt - t) / (r - oldr)
            if 0.15 < scale < 12.0
                step = scale * r
            end
        end
        oldt, oldr = t, r
        t += clamp(step, -6.0, 6.0)
        isfinite(t) || return nothing
    end
    return nothing
end

function _bubble_follow(f, T, x, cl, branch, lower, upper, initial, seed)
    lower < initial < upper || return nothing
    b = initial
    lo = lower
    hi = upper
    previous = nothing

    for iteration in 1:65
        s = _bubble_trial(f, T, x, cl, branch, b, seed)
        if s === nothing && seed !== nothing
            s = _bubble_trial(f, T, x, cl, branch, b, nothing)
        end

        if s === nothing
            previous === nothing && return nothing
            # A trial may have crossed a vapor spinodal or entered
            # the basin of the identical-phase solution.
            if b > previous.b
                hi = min(hi, b)
            else
                lo = max(lo, b)
            end
            trial = 0.5 * (previous.b + b)
            (trial == b || trial == previous.b) && return nothing
            b = trial
            seed = previous.t
            continue
        end

        if abs(s.F) <= 2.0e-11 * min(1.0, 10 * s.gap)
            return s
        end

        if s.F > 0.0
            lo = max(lo, b)
        else
            hi = min(hi, b)
        end
        lo < hi || return nothing

        # At composition stationarity the Gibbs-Duhem relation gives
        # dF/d(log P) = Z_liquid - Z_vapor.
        dz = s.zv - s.zl
        dz > 0.0 || return nothing
        increment = clamp(s.F / dz, -4.0, 4.0)
        trial = b * exp(increment)

        if !(lo < trial < hi)
            if lo > 0.0 && hi / lo > 4.0
                trial = exp(0.5 * (log(lo) + log(hi)))
            else
                trial = lo + 0.5 * (hi - lo)
            end
        end

        (trial == b || !(lo < trial < hi)) && return nothing
        previous = s
        seed = s.t
        b = trial
    end
    return nothing
end

# Re-evaluate both pressure equations and the independent component
# fugacity equations before accepting any candidate.
function _valid_bubble(f, T, x, cl, s)
    s === nothing && return false
    y = s.y
    cv = _coefficients(f, T, y)
    el = s.rl * cl.v
    ev = s.rv * cv.v
    0.0 < ev <= MAX_ETA || return false
    0.0 < el <= MAX_ETA || return false
    s.rl > s.rv > 0.0 || return false
    _slope(cl, el) > 0.0 || return false
    _slope(cv, ev) > 0.0 || return false
    abs(sum(y) - 1.0) < 1.0e-12 || return false

    pl = _scaled_pressure(cl, el) / cl.v
    pv = _scaled_pressure(cv, ev) / cv.v
    abs(pl - s.b) <= 2.0e-8 * s.b + 5.0e-10 * s.rl || return false
    abs(pv - s.b) <= 2.0e-8 * s.b + 5.0e-10 * s.rv || return false

    ul = _log_factors(f, T, x, cl, el, s.b)
    uv = _log_factors(f, T, y, cv, ev, s.b)
    for i in 1:2
        if x[i] == 0.0
            y[i] == 0.0 || return false
        else
            y[i] > 0.0 || return false
            residual = log(x[i]) + ul[i] - log(y[i]) - uv[i]
            abs(residual) <= 2.0e-8 || return false
        end
    end
    return true
end

function _find_bubble(f, T, x)
    cl = _coefficients(f, T, x)
    branches = _branches(cl)
    isempty(branches) && return nothing
    endpoint = x[1] == 0.0 || x[2] == 0.0

    # Start on the densest branch. If its pressure reaches zero,
    # the fugacities of the zero-pressure liquid give a useful
    # ideal-vapor estimate without any pure-component correlations.
    for branch in reverse(branches)
        left, right = branch
        lower = max(0.0, _scaled_pressure(cl, left) / cl.v)
        upper = _scaled_pressure(cl, right) / cl.v
        isfinite(upper) && upper > lower || continue

        if left > 0.0
            if lower == 0.0
                e0 = _invert(cl, branch, 0.0)
                if e0 !== nothing && e0 > 0.0
                    l1, l2, _ = _liquid_activities(f, T, x, cl, e0, 0.0)
                    estimate = exp(_logsum2(l1, l2))
                    if estimate > 0.0
                        start = min(0.65 * estimate, 0.8 * upper)
                        for factor in (1.0, 0.2, 0.025, 0.002, 0.0001)
                            s = _bubble_follow(f, T, x, cl, branch,
                                lower, upper, start * factor, nothing)
                            _valid_bubble(f, T, x, cl, s) && return s
                        end
                    end
                end
            else
                start = lower + min(1.0e-6 * (upper - lower),
                                    1.0e-7 * lower)
                if start <= lower
                    start = nextfloat(lower)
                end
                for seed in (nothing, 5.0, -5.0)
                    s = _bubble_follow(f, T, x, cl, branch,
                        lower, upper, start, seed)
                    _valid_bubble(f, T, x, cl, s) && return s
                end
            end
        end

        # A binary liquid may be part of a two-phase equilibrium
        # even when its own fixed-composition isotherm is monotone.
        # Try interior dense states and both enrichment directions.
        if !endpoint
            for e in (0.28, 0.22, 0.18, 0.14, 0.11, 0.08,
                      0.34, 0.40, 0.46, 0.055, 0.035)
                left < e < right || continue
                b = _scaled_pressure(cl, e) / cl.v
                lower < b < upper || continue
                for seed in (nothing, 4.0, -4.0)
                    s = _bubble_follow(f, T, x, cl, branch,
                        lower, upper, b, seed)
                    _valid_bubble(f, T, x, cl, s) && return s
                end
            end
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary vapor-liquid bubble point by equality of
component fugacities. A failed or indistinguishable-phase solution
returns `converged=false` and NaN numerical fields.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, f = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _positive_vector(molar_mass_g_mol, 2, "molar_mass_g_mol")

    s = _find_bubble(f, T, x)
    if s === nothing
        return (P_Pa=NaN, y_vapor=[NaN, NaN],
                rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
                converged=false)
    end

    y = [s.y[1], s.y[2]]
    y ./= sum(y)
    return (P_Pa=s.b * R * T, y_vapor=y,
            rho_liquid_mol_m3=s.rl, rho_vapor_mol_m3=s.rv,
            converged=true)
end