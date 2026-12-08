# The vapor composition is represented by an offset w from the liquid
# log-odds. Logarithms of y_i/x_i remain well behaved at pure endpoints.
function _tilt(x, w)
    if x[1] == 0.0
        return (0.0, 1.0), w, 0.0
    elseif x[2] == 0.0
        return (1.0, 0.0), 0.0, -w
    end
    a = log(x[1]) + w
    b = log(x[2])
    top = max(a, b)
    u = exp(a - top)
    v = exp(b - top)
    den = u + v
    logden = top + log(den)
    return (u / den, v / den), w - logden, -logden
end

# The pressure is determined by the vapor density. Inverting the liquid
# branch at that pressure enforces pressure equality at every iteration.
#
# At equal T and P the log fugacity difference can be evaluated as
# log(y_i*rhoV / (x_i*rhoL)) + mu_res,V/(RT) - mu_res,L/(RT).
# This avoids subtracting two large log(phi) values at low pressure.
function _bubble_trial(ctx, logcv, w)
    isfinite(w) && isfinite(logcv) || return nothing
    -700.0 < logcv < 700.0 || return nothing
    cv = exp(logcv)
    x = ctx.x
    y, logratio1, logratio2 = _tilt(x, w)
    v = _prepare(ctx.model, ctx.T, y)
    ev = cv * v.q
    0.0 < ev < ETA_MAX || return nothing
    zv = _zres(v, ev)
    pv = cv * (1.0 + zv)
    isfinite(pv) && pv > 0.0 || return nothing
    ctx.branch.pmin < pv < ctx.branch.pmax || return nothing
    bv = _stiffness(v, ev)
    isfinite(bv) && bv > 0.0 || return nothing

    l = ctx.liquid
    el = _invert(l, ctx.branch, pv)
    cl = el / l.q
    cl > cv * (1.0 + 1.0e-7) || return nothing
    bl = _stiffness(l, el)
    isfinite(bl) && bl > 0.0 || return nothing

    av = _ares(v, ev)
    al = _ares(l, el)
    zl = _zres(l, el)
    dv, zxv = _composition_derivatives(ctx.model, ctx.T, y, cv)
    dl, zxl = _composition_derivatives(ctx.model, ctx.T, x, cl)

    gap = log(cl / cv)
    common = -gap + av - al + zv - zl
    r1 = logratio1 + common + y[2] * dv - x[2] * dl
    r2 = logratio2 + common - y[1] * dv + x[1] * dl
    # Penalize approach to the coincident-density solution.
    merit = max(abs(r1), abs(r2)) / min(1.0, gap)
    all(isfinite, (merit, zxv, zxl, dv, dl, gap)) || return nothing
    return (cv=cv, cl=cl, ev=ev, el=el, y=y, p=pv,
            bv=bv, bl=bl, zxv=zxv, zxl=zxl, r1=r1, r2=r2,
            gap=gap, merit=merit)
end

# Derivative of the difference of residual chemical potentials with
# respect to the vapor log-odds, holding vapor molar density fixed.
function _delta_w(ctx, cv, w)
    if ctx.x[1] == 0.0 || ctx.x[2] == 0.0
        return 0.0
    end
    h = 2.0e-5
    yp, _, _ = _tilt(ctx.x, w + h)
    ym, _, _ = _tilt(ctx.x, w - h)
    dp, _ = _composition_derivatives(ctx.model, ctx.T, yp, cv)
    dm, _ = _composition_derivatives(ctx.model, ctx.T, ym, cv)
    return (dp - dm) / (2.0 * h)
end

# Linearization in log(rhoV) and the log-odds offset. The density
# derivative of a_x is Z_x, by equality of the mixed derivatives.
function _bubble_direction(ctx, t, w)
    x = ctx.x
    y = t.y
    ratio = t.cv / t.cl
    gamma = 1.0 + _delta_w(ctx, t.cv, w)
    f1 = 1.0 - ratio * (1.0 + x[2] * t.zxl / t.bl)
    f2 = 1.0 - ratio * (1.0 - x[1] * t.zxl / t.bl)
    zcomp = y[1] * y[2] * t.zxv

    j11 = t.bv * f1 + y[2] * t.zxv
    j21 = t.bv * f2 - y[1] * t.zxv
    j12 = zcomp * f1 + y[2] * gamma
    j22 = zcomp * f2 - y[1] * gamma

    det = j11 * j22 - j12 * j21
    scale = max(abs(j11 * j22), abs(j12 * j21), 1.0)
    if isfinite(det) && abs(det) > 1.0e-14 * scale
        du = (-t.r1 * j22 + t.r2 * j12) / det
        dw = (t.r1 * j21 - t.r2 * j11) / det
        return du, dw
    end
    return -(y[1] * t.r1 + y[2] * t.r2), t.r2 - t.r1
end

function _bubble_finish(ctx, t)
    t.gap > 1.0e-5 || return nothing
    t.merit < 2.0e-9 || return nothing
    v = _prepare(ctx.model, ctx.T, t.y)
    branches = _branches(v)
    # A vapor must lie on the branch connected to the dilute gas.
    t.ev <= first(branches).hi + 2.0e-12 || return nothing
    _check_root(v, t.ev, t.p)
    _check_root(ctx.liquid, t.el, t.p)
    pressure = t.p * R * ctx.T
    isfinite(pressure) && pressure > 0.0 || return nothing
    return (P_Pa=pressure, y_vapor=[t.y[1], t.y[2]],
            rho_liquid_mol_m3=t.cl, rho_vapor_mol_m3=t.cv,
            converged=true)
end

function _bubble_newton(ctx, logcv, w)
    t = _bubble_trial(ctx, logcv, w)
    t === nothing && return nothing
    for _ in 1:75
        if t.merit < 2.0e-11
            return _bubble_finish(ctx, t)
        end
        du, dw = _bubble_direction(ctx, t, w)
        fallback_u = -(t.y[1] * t.r1 + t.y[2] * t.r2)
        fallback_w = t.r2 - t.r1
        accepted = false

        for (step_u, step_w) in ((du, dw), (fallback_u, fallback_w))
            isfinite(step_u) && isfinite(step_w) || continue
            factor = max(1.0, abs(step_u) / 2.5, abs(step_w) / 4.0)
            step_u /= factor
            step_w /= factor
            damping = 1.0
            for _ in 1:25
                unew = logcv + damping * step_u
                wnew = w + damping * step_w
                trial = _bubble_trial(ctx, unew, wnew)
                if trial !== nothing &&
                        trial.merit < t.merit * (1.0 - 1.0e-4 * damping)
                    t = trial
                    logcv = unew
                    w = wnew
                    accepted = true
                    break
                end
                damping *= 0.5
            end
            accepted && break
        end

        if !accepted
            return _bubble_finish(ctx, t)
        end
    end
    return _bubble_finish(ctx, t)
end

# Construct feasible starting vapor densities using the overlap of the
# two pressure branches. The additional samples provide alternatives when
# the dilute-vapor estimate is outside the coexistence region.
function _bubble_seeds!(seeds, ctx, w, estimated_cv)
    y, _, _ = _tilt(ctx.x, w)
    v = _prepare(ctx.model, ctx.T, y)
    gas = first(_branches(v))
    gas.lo == 0.0 || return
    pmin = max(0.0, ctx.branch.pmin)
    pmax = min(gas.pmax, ctx.branch.pmax)
    pmin < pmax || return
    low = pmin == 0.0 ? 0.0 : _invert(v, gas, pmin)
    high = _invert(v, gas, pmax)
    high > low || return

    # Avoid near-zero stiffness at either end of the overlap.
    span = high - low
    estimate = clamp(estimated_cv * v.q,
                     low + 1.0e-8 * span, high - 1.0e-8 * span)
    for ev in (estimate, low + 0.005 * span, low + 0.04 * span,
               low + 0.15 * span, low + 0.35 * span,
               low + 0.60 * span, low + 0.82 * span,
               low + 0.96 * span, low + 0.995 * span)
        ev > 0.0 || continue
        u = log(ev / v.q)
        t = _bubble_trial(ctx, u, w)
        t === nothing && continue
        push!(seeds, (t.merit, u, w))
    end
    return
end

function _try_seeds(ctx, seeds, limit)
    sort!(seeds; by=first)
    for j in 1:min(length(seeds), limit)
        _, u, w = seeds[j]
        result = _bubble_newton(ctx, u, w)
        result === nothing || return result
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Find an isothermal binary bubble point by matching both component
fugacities on distinct liquid and vapor density branches. Pure-composition
endpoints are supported. Throws an error if no distinct solution converges.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model, x = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    model.n == 2 ||
        throw(ArgumentError("bubble_point requires two component parameters"))
    _mass(molar_mass_g_mol, x, model.n)
    l = _prepare(model, T, x)
    branch = last(_branches(l))
    branch.pmax > 0.0 ||
        error("liquid branch has no positive pressure range")
    ctx = (model=model, T=T, x=x, liquid=l, branch=branch)

    # At low pressure, ideal vapor partial densities are proportional
    # to x_i*rhoL*exp(mu_res,i,L/(RT)).
    if branch.lo > 0.0 && branch.pmin <= 0.0
        el = _invert(l, branch, 0.0)
    else
        el = clamp(0.30, branch.lo + 0.03 * (branch.hi - branch.lo),
                   branch.hi - 0.03 * (branch.hi - branch.lo))
    end
    cl = el / l.q
    dl, _ = _composition_derivatives(model, T, x, cl)
    base = _ares(l, el) + _zres(l, el)
    mu1 = base + x[2] * dl
    mu2 = base - x[1] * dl
    estimated_cv = cl * (x[1] * exp(clamp(mu1, -650.0, 50.0)) +
                         x[2] * exp(clamp(mu2, -650.0, 50.0)))
    isfinite(dl) && isfinite(estimated_cv) && estimated_cv > 0.0 ||
        error("unable to construct a bubble-point initial estimate")

    seeds = Tuple{Float64,Float64,Float64}[]
    _bubble_seeds!(seeds, ctx, dl, estimated_cv)
    result = _try_seeds(ctx, seeds, 5)
    result === nothing || return result

    # Broaden the composition search for asymmetric or near-critical systems.
    empty!(seeds)
    if x[1] > 0.0 && x[2] > 0.0
        for w in (0.0, 0.25 * dl, 0.50 * dl, 0.75 * dl,
                  1.25 * dl, 1.5 * dl, dl - 1.0, dl + 1.0,
                  -0.25, 0.25, -1.0, 1.0, -2.5, 2.5,
                  -5.0, 5.0, -9.0, 9.0)
            _bubble_seeds!(seeds, ctx, w, estimated_cv)
        end
    else
        _bubble_seeds!(seeds, ctx, dl, estimated_cv)
    end
    result = _try_seeds(ctx, seeds, 24)
    result === nothing &&
        error("no distinct liquid-vapor bubble point converged at this temperature and composition")
    return result
end