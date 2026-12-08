# Isothermal bubble calculations use logarithmic pressure and vapor
# composition coordinates. Densities are solved within their respective
# increasing-pressure intervals at each trial.

@inline function _fractions_from_logit(q)
    if q >= 0.0
        t = exp(-q)
        return (1.0 / (1.0 + t), t / (1.0 + t))
    else
        t = exp(q)
        return (t / (1.0 + t), 1.0 / (1.0 + t))
    end
end

@inline function _logsum(a, b)
    v = max(a, b)
    return v + log1p(exp(min(a, b) - v))
end

function _bubble_result(T, pr, y, rhoL, rhoV)
    P = pr * R * T
    isfinite(P) && P > 0.0 && isfinite(rhoL) && isfinite(rhoV) &&
        rhoL > rhoV > 0.0 ||
        error("Invalid bubble-point solution")
    vapor = [y[1], y[2]]
    vapor ./= sum(vapor)
    return (P_Pa=P, y_vapor=vapor,
            rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
            converged=true)
end

# At a binary composition endpoint the active compound obeys a scalar
# saturation equation. The absent component has zero vapor fraction.
function _endpoint_bubble(T, x, c, intervals)
    length(intervals) >= 2 ||
        error("No distinct liquid and vapor branches at this temperature")
    liquid = last(intervals)
    vapor = first(intervals)
    plow, phigh = _pressure_limits(c, liquid)
    _, pvmax = _pressure_limits(c, vapor)
    upper = min(phigh, pvmax)
    lower = max(0.0, plow)
    upper > lower || error("No overlap between liquid and vapor pressures")

    width = upper - lower
    p1 = lower > 0.0 ? lower + 1.0e-10 * width : upper * exp(-250.0)
    p2 = upper - 1.0e-10 * width
    p2 > p1 > 0.0 || error("Saturation interval is numerically unresolved")

    function difference(u)
        pr = exp(u)
        el = _density_root(c, liquid, pr)
        ev = _density_root(c, vapor, pr)
        (el !== nothing && ev !== nothing) ||
            error("Could not solve saturation densities")
        zl = pr * c.volume / el
        zv = pr * c.volume / ev
        return log(ev / el) + _helmholtz(c, ev) -
               _helmholtz(c, el) + zv - zl
    end

    u1, u2 = log(p1), log(p2)
    f1, f2 = difference(u1), difference(u2)
    f1 <= 0.0 <= f2 || error("No saturation fugacity crossing")
    u = _bisect(difference, u1, u2, f1, f2)
    abs(difference(u)) <= 1.0e-8 ||
        error("Saturation fugacity residual did not converge")
    pr = exp(u)
    el = _density_root(c, liquid, pr)
    ev = _density_root(c, vapor, pr)
    (el !== nothing && ev !== nothing && el > ev * (1.0 + 1.0e-7)) ||
        error("Saturation roots coalesced")
    return _bubble_result(T, pr, x, el / c.volume, ev / c.volume)
end

# All quantities here are dimensionless except the molar density.
# delta is d(mu1/RT - mu2/RT)/d(log P) at fixed composition.
function _phase_point(c, cx, eta, pr)
    rho = eta / c.volume
    z = pr / rho
    slope = _stiffness(c, eta)
    slope > 1.0e-12 || return nothing
    ax, zx = _composition_derivatives(cx, rho)
    a = _helmholtz(c, eta)
    delta = z * zx / slope
    common = a + z - 1.0
    all(isfinite, (rho, z, slope, ax, zx, delta, common)) || return nothing
    return (rho=rho, z=z, slope=slope, ax=ax, zx=zx,
            delta=delta, common=common)
end

# d[(mu1-mu2)/RT]/d(logit(x1)) at fixed T,P. The central difference
# acts on the composition derivative of a at fixed density. The last
# term accounts for the pressure constraint.
function _composition_stiffness(T, q, p, point)
    h = 2.0e-5
    ym = _fractions_from_logit(q - h)
    yp = _fractions_from_logit(q + h)
    y = _fractions_from_logit(q)
    cm = _composition_mix(T, ym, p)
    cp = _composition_mix(T, yp, p)
    am = imag(_helmholtz(cm, point.rho * cm.volume)) / CS_STEP
    ap = imag(_helmholtz(cp, point.rho * cp.volume)) / CS_STEP
    return 1.0 + (ap - am) / (2.0 * h) -
           y[1] * y[2] * point.zx^2 / point.slope
end

function _bubble_trial(ctx, u, q)
    isfinite(u) && isfinite(q) && abs(q) < 700.0 || return nothing
    pr = exp(u)
    isfinite(pr) && pr > 0.0 || return nothing
    y = _fractions_from_logit(q)
    el = _density_root(ctx.c, ctx.liquid, pr)
    el === nothing && return nothing

    cv = _mix(ctx.T, y, ctx.p)
    vapor = first(_branches(cv))
    ev = _density_root(cv, vapor, pr)
    ev === nothing && return nothing

    rhoL = el / ctx.c.volume
    rhoV = ev / cv.volume
    gap = 1.0 - rhoV / rhoL
    gap > 1.0e-7 || return nothing

    l = _phase_point(ctx.c, ctx.cx, el, pr)
    cvx = _composition_mix(ctx.T, y, ctx.p)
    v = _phase_point(cv, cvx, ev, pr)
    (l !== nothing && v !== nothing) || return nothing

    x = ctx.x
    # log(f_i^V/f_i^L) using f_i = x_i rho RT exp(mu_i^res/RT).
    shared = log(rhoV / rhoL) + v.common - l.common
    f1 = log(y[1]) - log(x[1]) + shared + y[2] * v.ax - x[2] * l.ax
    f2 = log(y[2]) - log(x[2]) + shared - y[1] * v.ax + x[1] * l.ax
    # Dividing by the density separation suppresses convergence to a
    # coincident single-phase solution.
    score = max(abs(f1), abs(f2)) / gap
    isfinite(score) || return nothing
    return (u=u, q=q, pr=pr, y=y, liquid=l, vapor=v,
            f1=f1, f2=f2, gap=gap, score=score)
end

function _bubble_newton(ctx, u, q)
    current = _bubble_trial(ctx, u, q)
    current === nothing && return nothing
    for iteration in 1:60
        y = current.y
        l, v = current.liquid, current.vapor
        dv = _composition_stiffness(ctx.T, current.q, ctx.p, v)
        if current.score <= 2.0e-10
            dl = _composition_stiffness(ctx.T, ctx.qx, ctx.p, l)
            if isfinite(dv) && isfinite(dl) && dv > 0.0 && dl > 0.0
                return _bubble_result(ctx.T, current.pr, y, l.rho, v.rho)
            end
            return nothing
        end

        # Gibbs-Duhem eliminates the vapor composition increment from
        # the y-weighted equation. Subtracting the two equations then
        # gives the logit increment.
        weighted = y[1] * current.f1 + y[2] * current.f2
        dp = v.z - l.z - (y[1] - ctx.x[1]) * l.delta
        if !isfinite(dp) || abs(dp) < 1.0e-13 ||
           !isfinite(dv) || abs(dv) < 1.0e-12
            return nothing
        end
        du = -weighted / dp
        dq = -(current.f1 - current.f2 + (v.delta - l.delta) * du) / dv
        isfinite(du) && isfinite(dq) || return nothing
        scale = max(1.0, abs(du) / 2.5, abs(dq) / 4.0)
        du /= scale
        dq /= scale

        accepted = false
        step = 1.0
        for attempt in 1:22
            trial = _bubble_trial(ctx, current.u + step * du,
                                  current.q + step * dq)
            if trial !== nothing &&
               (trial.score < current.score * (1.0 - 1.0e-4 * step) ||
                trial.score <= 2.0e-10)
                current = trial
                accepted = true
                break
            end
            step *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

# A low-pressure liquid supplies component fugacities for an ideal
# incipient-vapor estimate. Multiple starts also cover positive-pressure
# liquid spinodals and mixtures containing a supercritical component.
function _bubble_start(ctx, eta, qfactor, use_reference_pressure)
    x = ctx.x
    rho = eta / ctx.c.volume
    ax, _ = _composition_derivatives(ctx.cx, rho)
    common = _helmholtz(ctx.c, eta) + _zres(ctx.c, eta)
    logp_ideal = log(rho) + common +
        _logsum(log(x[1]) + x[2] * ax, log(x[2]) - x[1] * ax)
    q = ctx.qx + qfactor * ax
    isfinite(logp_ideal) && isfinite(q) && abs(q) < 700.0 || return nothing

    y = _fractions_from_logit(q)
    cv = _mix(ctx.T, y, ctx.p)
    _, pvmax = _pressure_limits(cv, first(_branches(cv)))
    lower = max(0.0, ctx.pmin)
    upper = min(ctx.pmax, pvmax)
    upper > lower || return nothing
    span = upper - lower

    if use_reference_pressure
        pref = _eta_pressure(ctx.c, eta) / ctx.c.volume
        pref > 0.0 || return nothing
        u = log(pref)
    else
        u = logp_ideal
    end

    # Start strictly inside the two admissible pressure intervals.
    if lower > 0.0
        margin = min(0.15 * span, 0.10 * lower)
        u = max(u, log(lower + margin))
    end
    u = min(u, log(upper - 0.10 * span))
    u = max(u, log(upper) - 250.0)
    return _bubble_newton(ctx, u, q)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Find isothermal binary vapor-liquid coexistence at fixed liquid composition.
The result contains pressure in Pa, vapor mole fractions, and liquid and vapor
molar densities in mol/m³. A failure to find distinct coexisting phases
raises an error.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(DimensionMismatch("bubble_point requires exactly two components"))
    _positive_vector(molar_mass_g_mol, "molar_mass_g_mol", 2)
    c = _mix(T, x, p)
    intervals = _branches(c)
    if x[1] == 0.0 || x[2] == 0.0
        return _endpoint_bubble(T, x, c, intervals)
    end

    liquid = last(intervals)
    pmin, pmax = _pressure_limits(c, liquid)
    pmax > max(0.0, pmin) ||
        error("No positive-pressure liquid branch")
    cx = _composition_mix(T, x, p)
    ctx = (T=T, x=x, p=p, c=c, cx=cx, liquid=liquid,
           pmin=pmin, pmax=pmax, qx=log(x[1]) - log(x[2]))

    seeds = Float64[]
    if length(intervals) >= 2
        _, vmax = _pressure_limits(c, first(intervals))
        low = max(0.0, pmin)
        high = min(pmax, vmax)
        if high > low
            pref = low == 0.0 ? min(high * 0.01, 1.0e-7 / c.volume) :
                   low + 0.25 * (high - low)
            e = _density_root(c, liquid, pref)
            e !== nothing && push!(seeds, e)
        end
    end

    # Additional seeds span compressed and near-critical liquids.
    for eta in (0.30, 0.22, 0.15, 0.38, 0.10, 0.45, 0.065)
        if liquid[1] < eta < liquid[2] &&
           _eta_pressure(c, eta) > 0.0 &&
           all(e -> abs(e - eta) > 1.0e-5, seeds)
            push!(seeds, eta)
        end
    end
    if isempty(seeds)
        push!(seeds, 0.5 * (liquid[1] + liquid[2]))
    end

    for eta in seeds
        for factor in (1.0, 0.5, 1.5, 0.0)
            result = _bubble_start(ctx, eta, factor, false)
            result !== nothing && return result
        end
        for factor in (0.5, 1.0)
            result = _bubble_start(ctx, eta, factor, true)
            result !== nothing && return result
        end
    end

    error("Bubble point did not converge to distinct, locally stable phases")
end