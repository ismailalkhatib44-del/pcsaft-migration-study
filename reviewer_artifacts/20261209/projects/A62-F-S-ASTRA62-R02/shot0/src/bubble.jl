# Isothermal binary bubble calculation.
#
# At a trial pressure the liquid composition is fixed. The vapor
# composition minimizes the vapor tangent-plane distance on its
# low-density branch. The outer pressure iteration zeros this distance.
# Chemical potentials use log(rho) + mu_res/(RT) to avoid subtracting
# large log(Z) terms at low liquid pressure.

function _failed_bubble()
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false)
end

@inline function _fractions(v)
    if v >= 0.0
        z = exp(-v)
        return (1.0 / (1.0 + z), z / (1.0 + z))
    else
        z = exp(v)
        return (z / (1.0 + z), 1.0 / (1.0 + z))
    end
end

@inline function _log_weighted(x, a, b)
    x[1] == 0.0 && return b
    x[2] == 0.0 && return a
    u = log(x[1]) + a
    v = log(x[2]) + b
    w = max(u, v)
    return w + log(exp(u - w) + exp(v - w))
end

function _vapor_at(ctx, P, y)
    c = _curve(ctx.T, y, ctx.p)
    intervals = _branches(c)
    isempty(intervals) && return nothing
    e = _eta_root(c, P * c.scale / ctx.RT, intervals[1])
    e === nothing && return nothing
    e > 0.0 || return nothing
    return _chemical(ctx.T, y, ctx.p, c, e)
end

function _phase_pair(ctx, P, liquid, vapor, y, v)
    vapor.rho > 0.0 && vapor.rho < liquid.rho * (1.0 - 1.0e-6) ||
        return nothing
    f = log(liquid.rho / vapor.rho) +
        _log_weighted(ctx.x, liquid.mu[1] - vapor.mu[1],
                      liquid.mu[2] - vapor.mu[2])
    # At stationary vapor composition, df/dlog(P) = Z_liquid - Z_vapor.
    slope = (P / ctx.RT) * (inv(vapor.rho) - inv(liquid.rho))
    isfinite(f) && isfinite(slope) && slope > 0.0 || return nothing
    return (P=P, f=f, slope=slope, y=y, v=v,
            rl=liquid.rho, rv=vapor.rho)
end

# Solve log(y1/y2) + muV1 - muV2 = log(x1/x2) + muL1 - muL2.
# A secant acceleration is used when it preserves the bracket.
function _stationary_vapor(ctx, P, liquid, guess)
    rhs = ctx.logitx + liquid.diff
    v = clamp(guess, -700.0, 700.0)
    prev = NaN
    rprev = NaN
    lower = -Inf
    upper = Inf
    missing_steps = 0
    for iteration in 1:55
        y = _fractions(v)
        vapor = _vapor_at(ctx, P, y)
        if vapor === nothing
            if !isfinite(prev) || missing_steps >= 12 || abs(v - prev) < 1.0e-12
                return nothing
            end
            v = 0.5 * (v + prev)
            missing_steps += 1
            continue
        end
        r = v - rhs + vapor.diff
        isfinite(r) || return nothing
        if abs(r) < 2.0e-11
            return _phase_pair(ctx, P, liquid, vapor, y, v)
        end
        if r < 0.0
            lower = v
        else
            upper = v
        end
        lower < upper || return nothing

        step = r
        if isfinite(prev) && v != prev
            derivative = (r - rprev) / (v - prev)
            if isfinite(derivative) && derivative > 1.0e-5
                step = r / derivative
            end
        end
        nextv = v - clamp(step, -12.0, 12.0)
        if !(lower < nextv < upper)
            if isfinite(lower) && isfinite(upper)
                nextv = 0.5 * (lower + upper)
            else
                nextv = v - clamp(r, -8.0, 8.0)
            end
        end
        nextv = clamp(nextv, -700.0, 700.0)
        nextv == v && return nothing
        prev, rprev = v, r
        v = nextv
    end
    return nothing
end

function _bubble_trial(ctx, P, seed)
    P > 0.0 && isfinite(P) || return nothing
    el = _eta_root(ctx.c, P * ctx.c.scale / ctx.RT, ctx.liquid_branch)
    el === nothing && return nothing
    liquid = _chemical(ctx.T, ctx.x, ctx.p, ctx.c, el)
    if ctx.endpoint
        ev = _eta_root(ctx.c, P * ctx.c.scale / ctx.RT, ctx.vapor_branch)
        ev === nothing && return nothing
        ev > 0.0 || return nothing
        vapor = _chemical(ctx.T, ctx.x, ctx.p, ctx.c, ev)
        return _phase_pair(ctx, P, liquid, vapor, ctx.x, 0.0)
    end

    ideal = ctx.logitx + liquid.diff
    guesses = (seed, ideal, max(5.0, ideal + 3.0, ctx.logitx + 4.0),
               min(-5.0, ideal - 3.0, ctx.logitx - 4.0))
    for i in eachindex(guesses)
        guess = guesses[i]
        isfinite(guess) || continue
        duplicate = false
        for j in 1:(i - 1)
            if abs(guess - guesses[j]) < 1.0e-8
                duplicate = true
                break
            end
        end
        duplicate && continue
        trial = _stationary_vapor(ctx, P, liquid, guess)
        trial === nothing || return trial
    end
    return nothing
end

# Confirm both pressure equations and the component fugacity equalities
# before declaring convergence. A missing component at a pure endpoint
# has no independent equilibrium equation.
function _verify_bubble(ctx, s)
    s === nothing && return false
    s.P > 0.0 && s.rl > s.rv > 0.0 || return false
    abs(sum(s.y) - 1.0) < 1.0e-12 || return false
    cv = _curve(ctx.T, s.y, ctx.p)
    el = ctx.c.scale * s.rl
    ev = cv.scale * s.rv
    0.0 < el <= ETA_MAX && 0.0 < ev <= ETA_MAX || return false
    _slope(ctx.c, el) > 0.0 && _slope(cv, ev) > 0.0 || return false
    l = _chemical(ctx.T, ctx.x, ctx.p, ctx.c, el)
    v = _chemical(ctx.T, s.y, ctx.p, cv, ev)
    for phase in (l, v)
        ztarget = s.P / (ctx.RT * phase.rho)
        abs(1.0 + phase.zr - ztarget) <=
            2.0e-9 * max(1.0, abs(ztarget), abs(phase.zr)) || return false
    end
    for i in 1:2
        ctx.x[i] == 0.0 && continue
        s.y[i] > 0.0 || return false
        residual = log(ctx.x[i]) - log(s.y[i]) +
                   log(s.rl / s.rv) + l.mu[i] - v.mu[i]
        abs(residual) < 2.0e-8 || return false
    end
    return true
end

function _bubble_result(ctx, s)
    _verify_bubble(ctx, s) || return _failed_bubble()
    return (P_Pa=s.P, y_vapor=[s.y[1], s.y[2]],
            rho_liquid_mol_m3=s.rl, rho_vapor_mol_m3=s.rv,
            converged=true)
end

# Low pressures have positive f. Failure to reach the vapor branch at
# an elevated trial pressure supplies an upper search bound, but never
# constitutes convergence.
function _pressure_search(ctx, initial, initial_seed)
    P = initial
    seed = initial_seed
    low = 0.0
    high = Inf
    lowseed = NaN
    best = nothing
    for iteration in 1:85
        isfinite(P) && ctx.pmin < P <= ctx.pmax || break
        s = _bubble_trial(ctx, P, seed)
        if s === nothing
            high = min(high, P)
            seed = lowseed
        else
            if best === nothing || abs(s.f) < abs(best.f)
                best = s
            end
            if abs(s.f) < 3.0e-11
                return s
            end
            seed = s.v
            if s.f > 0.0
                low = P
                lowseed = s.v
            else
                high = P
            end
        end

        nextP = NaN
        if s !== nothing
            delta = clamp(s.f / s.slope, -3.0, 3.0)
            nextP = P * exp(delta)
        end
        floorP = max(low, ctx.pmin)
        ceilingP = min(high, ctx.pmax)
        floorP < ceilingP || break
        if !(isfinite(nextP) && floorP < nextP < ceilingP)
            if low > 0.0 && isfinite(high)
                nextP = exp(0.5 * (log(low) + log(high)))
            elseif isfinite(high)
                nextP = ctx.pmin > 0.0 ?
                    0.5 * (ctx.pmin + high) : high * 0.4
            elseif low > 0.0
                nextP = min(2.0 * low, 0.5 * (low + ctx.pmax))
            else
                break
            end
        end
        nextP == P && break
        P = nextP
        if isfinite(high) && low > 0.0 && high - low < 2.0e-13 * high
            break
        end
    end
    if best !== nothing && abs(best.f) < 2.0e-9
        return best
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute binary vapor-liquid equilibrium at a specified liquid
composition and temperature. Pure endpoints use the same EOS.
A failed search returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(DimensionMismatch("bubble_point requires two components"))
    _positive_vector(molar_mass_g_mol, 2, "molar_mass_g_mol")
    c = _checked_curve(T, x, p)
    intervals = _branches(c)
    isempty(intervals) && return _failed_bubble()
    lb = intervals[end]
    vb = intervals[1]
    endpoint = x[1] == 0.0 || x[2] == 0.0
    endpoint && length(intervals) < 2 && return _failed_bubble()
    RT = R * T
    pscale = RT / c.scale
    pmin = max(0.0, _reduced_pressure(c, lb[1]) * pscale)
    pmax = _reduced_pressure(c, lb[2]) * pscale
    if endpoint
        pmax = min(pmax, _reduced_pressure(c, vb[2]) * pscale)
    end
    isfinite(pmax) && pmax > pmin || return _failed_bubble()
    logitx = endpoint ? 0.0 : log(x[1]) - log(x[2])
    ctx = (T=T, RT=RT, x=x, p=p, c=c, liquid_branch=lb,
           vapor_branch=vb, endpoint=endpoint, logitx=logitx,
           pmin=pmin, pmax=pmax)

    # For a subcritical liquid branch, its zero-pressure chemical
    # potentials give a useful ideal-vapor starting estimate.
    if lb[1] > 0.0
        start = NaN
        seed = NaN
        if pmin == 0.0
            e0 = _eta_root(c, 0.0, lb)
            if e0 !== nothing && e0 > 0.0
                l0 = _chemical(T, x, p, c, e0)
                log_est = log(l0.rho) + log(RT) +
                          _log_weighted(x, l0.mu[1], l0.mu[2])
                start = exp(min(log_est - log(2.0), log(pmax) - 0.01))
                seed = endpoint ? 0.0 : logitx + l0.diff
            end
        else
            start = pmin + min(0.01 * (pmax - pmin),
                               max(1.0e-9 * pmin, 1.0e-14 * pscale))
        end
        if isfinite(start) && pmin < start < pmax
            s = _pressure_search(ctx, start, seed)
            if s !== nothing && _verify_bubble(ctx, s)
                return _bubble_result(ctx, s)
            end
        end
    end

    # Mixtures may exhibit VLE even for a monotonic isotherm at the
    # specified liquid composition. Search liquid packing fractions
    # for a nontrivial stationary vapor and continue in pressure.
    endpoint && return _failed_bubble()
    bottom = max(lb[1], 0.002)
    top = min(lb[2], 0.65)
    top > bottom || return _failed_bubble()
    seed = NaN
    attempts = 0
    for j in 1:100
        e = bottom + (top - bottom) * (j / 101.0)^1.35
        P = _reduced_pressure(c, e) * pscale
        pmin < P < pmax || continue
        s = _bubble_trial(ctx, P, seed)
        s === nothing && continue
        seed = s.v
        if abs(s.f) < 3.0e-11 && _verify_bubble(ctx, s)
            return _bubble_result(ctx, s)
        end
        if s.f > 0.0 || attempts == 0
            attempts += 1
            solution = _pressure_search(ctx, P, seed)
            if solution !== nothing && _verify_bubble(ctx, solution)
                return _bubble_result(ctx, solution)
            end
            attempts >= 8 && break
        end
    end
    return _failed_bubble()
end