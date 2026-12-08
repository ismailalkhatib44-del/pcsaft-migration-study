# Binary isothermal coexistence.
#
# The independent variables are log(rho_L), log(rho_V), and
# q = log(y1/y2). Chemical potentials are compared at fixed volume
# using log(rho*x_i) + mu_res_i/RT. This avoids log(Z_L) during
# iterations that cross the zero-pressure liquid density.

@inline function _vapor_composition(q)
    b = exp(-abs(q))
    if q >= 0.0
        return (1.0 / (1.0 + b), b / (1.0 + b))
    end
    return (b / (1.0 + b), 1.0 / (1.0 + b))
end

function _bubble_trial(env, el, rv, q)
    cl = env.cl
    x = env.x
    T = env.T
    model = env.model
    isfinite(el) && isfinite(rv) && isfinite(q) || return nothing
    env.lo < el < env.hi || return nothing
    rv > 0.0 && abs(q) < 700.0 || return nothing
    rl = el / cl.scale
    ratio = rv / rl
    0.0 < ratio < 1.0 - 1.0e-7 || return nothing

    y = env.pure ? (x[1], x[2]) : _vapor_composition(q)
    cv = _curve(model, T, y)
    ev = cv.scale * rv
    0.0 < ev < ETA_MAX || return nothing
    bl = _slope(cl, el)
    bv = _slope(cv, ev)
    bl > 0.0 && bv > 0.0 || return nothing
    zl = _z(cl, el)
    zv = _z(cv, ev)
    zv > 0.0 || return nothing

    al = _energy(cl, el)
    av = _energy(cv, ev)
    fp = zl - ratio * zv
    g = log(rl) - log(rv) + al - av + zl - zv
    if env.pure
        axl = 0.0
        axv = 0.0
        zxl = 0.0
        zxv = 0.0
        diff = 0.0
    else
        axl, zxl = _composition_derivatives(model, T, x, rl)
        axv, zxv = _composition_derivatives(model, T, y, rv)
        diff = env.logitx - q + axl - axv
        g += (y[1] - x[1]) * axl +
             y[1] * (log(x[1]) - log(y[1])) +
             y[2] * (log(x[2]) - log(y[2]))
    end
    merit = max(abs(fp), abs(g), abs(diff))
    all(isfinite, (merit, bl, bv, zl, zv, zxl, zxv)) || return nothing
    return (el=el, ev=ev, rl=rl, rv=rv, q=q, y=y, ratio=ratio,
            bl=bl, bv=bv, zl=zl, zv=zv, zxl=zxl, zxv=zxv,
            fp=fp, g=g, diff=diff, merit=merit, cv=cv)
end

# The only second composition derivative needed by the Newton step.
# Use a centered difference in logit coordinates of the complex-step
# first derivative. The composition remains normalized and positive.
function _vapor_curvature(env, s)
    env.pure && return 1.0
    h = 2.0e-5
    yp = _vapor_composition(s.q + h)
    ym = _vapor_composition(s.q - h)
    ap = _composition_derivatives(env.model, env.T, yp, s.rv)[1]
    am = _composition_derivatives(env.model, env.T, ym, s.rv)[1]
    return 1.0 + (ap - am) / (2.0 * h)
end

# Linearize pressure equality and the two chemical-potential equations.
# The sum of the chemical-potential rows is weighted by the current y.
# B = d(P/RT)/d(rho), and d(a_x)/d(log rho) = Z_x.
function _bubble_step(env, s)
    r = s.ratio
    dy = s.y[1] - env.x[1]
    h = s.y[1] * s.y[2]
    denom = (1.0 - r) * s.bl - r * dy * s.zxl
    abs(denom) > 1.0e-15 || return nothing
    dl = (r * s.g - s.fp) / denom
    dp = (s.g - s.fp + dy * s.zxl * dl) / (1.0 - r)
    rhs = s.diff + s.zxl * dl
    curvature = _vapor_curvature(env, s)
    det = s.bv * curvature - h * s.zxv^2
    abs(det) > 1.0e-15 || return nothing
    dv = (curvature * dp - h * s.zxv * rhs) / det
    dq = (s.bv * rhs - s.zxv * dp) / det
    all(isfinite, (dl, dv, dq)) || return nothing
    return dl, dv, dq
end

function _bubble_converged(s)
    return abs(s.g) <= 2.0e-10 &&
           abs(s.diff) <= 2.0e-10 &&
           abs(s.fp) <= 3.0e-13 + 1.0e-11 * s.ratio * s.zv &&
           s.zl > 0.0 && s.ratio < 1.0 - 1.0e-5
end

function _bubble_newton(env, el, rv, q)
    s = _bubble_trial(env, el, rv, q)
    s === nothing && return nothing
    for iteration in 1:100
        if _bubble_converged(s)
            # Reject a dense second root masquerading as a vapor.
            branches = _branches(s.cv)
            isempty(branches) && return nothing
            s.ev <= branches[1][2] + 1.0e-10 || return nothing
            return s
        end
        step = _bubble_step(env, s)
        step === nothing && return nothing
        dl, dv, dq = step
        alpha = 1.0 / max(1.0, abs(dl) / 0.20,
                          abs(dv) / 2.0, abs(dq) / 4.0)
        accepted = false
        for backtrack in 1:30
            etry = s.el * exp(alpha * dl)
            rtry = s.rv * exp(alpha * dv)
            qtry = s.q + alpha * dq
            t = _bubble_trial(env, etry, rtry, qtry)
            if t !== nothing
                if t.merit < s.merit * (1.0 - 1.0e-4 * alpha) ||
                   _bubble_converged(t)
                    s = t
                    accepted = true
                    break
                end
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

# Obtain a low-pressure liquid estimate and an ideal-vapor estimate
# from its residual chemical potentials.
function _bubble_seed(env, el, enrichment, vapor_scale)
    cl = env.cl
    x = env.x
    rl = el / cl.scale
    al = _energy(cl, el)
    zl = _z(cl, el)
    base = al + zl - 1.0
    if env.pure
        q = 0.0
        y = (x[1], x[2])
        logrv = log(rl) + base
    else
        ax = _composition_derivatives(env.model, env.T, x, rl)[1]
        q = clamp(env.logitx + enrichment * ax, -650.0, 650.0)
        y = _vapor_composition(q)
        a1 = log(x[1]) + base + x[2] * ax
        a2 = log(x[2]) + base - x[1] * ax
        high = max(a1, a2)
        logrv = log(rl) + high + log1p(exp(-abs(a1 - a2)))
    end
    cv = _curve(env.model, env.T, y)
    rv = min(exp(clamp(logrv, -680.0, 680.0)) * vapor_scale,
             0.075 / cv.scale, 0.55 * rl)
    for iteration in 1:60
        ev = rv * cv.scale
        if _slope(cv, ev) > 0.0 && _z(cv, ev) > 0.0
            break
        end
        rv *= 0.5
    end
    return rv, q
end

function _bubble_result(s, T)
    p = R * T * s.rv * s.zv
    y = [s.y[1], s.y[2]]
    y ./= sum(y)
    isfinite(p) && p > 0.0 ||
        error("nonpositive bubble pressure")
    return (P_Pa=p, y_vapor=y,
            rho_liquid_mol_m3=s.rl, rho_vapor_mol_m3=s.rv,
            converged=true)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary bubble point by equating pressure and
component fugacities. A zero mole fraction selects the pure saturation
limit. Failure to find distinct phases raises an error.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model, x = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _positive_vector(molar_mass_g_mol, 2, "molar_mass_g_mol")
    pure = x[1] == 0.0 || x[2] == 0.0
    logitx = pure ? 0.0 : log(x[1]) - log(x[2])
    cl = _curve(model, T, x)
    branches = _branches(cl)
    isempty(branches) && error("no liquid density branch found")
    if pure && length(branches) < 2
        error("no distinct pure-fluid liquid and vapor branches found")
    end

    # Start on the densest mechanically stable branch with positive
    # attainable pressure. A supercritical mixture isotherm can also
    # support a coexistence solution at a different vapor composition.
    for branch in reverse(branches)
        lo, hi = branch
        _reduced_pressure(cl, hi) > 0.0 || continue
        if lo == 0.0 && length(branches) > 1
            continue
        end
        env = (model=model, T=T, x=x, cl=cl, pure=pure,
               logitx=logitx, lo=lo, hi=hi)

        if lo > 0.0 && _reduced_pressure(cl, lo) < 0.0
            e0 = _bisect(e -> _reduced_pressure(cl, e), lo, hi)
        else
            e0 = max(0.24, lo + 0.025)
        end
        margin = min(1.0e-7, 0.01 * (hi - lo))
        e0 = clamp(e0, lo + margin, hi - margin)
        starts = (e0,
                  clamp(e0 + 0.035, lo + margin, hi - margin),
                  clamp(max(0.32, lo + 0.06), lo + margin, hi - margin))

        for el in starts
            for (enrichment, amount) in ((1.0, 1.0), (0.65, 0.55),
                                         (1.0, 0.20), (0.30, 0.75),
                                         (0.0, 0.40), (1.4, 0.60))
                rv, q = _bubble_seed(env, el, enrichment, amount)
                s = _bubble_newton(env, el, rv, q)
                if s !== nothing
                    return _bubble_result(s, T)
                end
            end
        end

        # Additional starts near the upper part of the vapor branch
        # help when the two phases approach each other.
        if !pure
            for delta in (0.0, 0.5, -0.5, 1.5, -1.5)
                q = clamp(logitx + delta, -650.0, 650.0)
                y = _vapor_composition(q)
                cv = _curve(model, T, y)
                vb = _branches(cv)
                isempty(vb) && continue
                vmax = min(vb[1][2], 0.20)
                for frac in (0.35, 0.70, 0.92)
                    rv = frac * vmax / cv.scale
                    el = clamp(max(e0, lo + 0.02, 1.15 * rv * cl.scale),
                               lo + margin, hi - margin)
                    s = _bubble_newton(env, el, rv, q)
                    if s !== nothing
                        return _bubble_result(s, T)
                    end
                end
            end
        end
    end
    error("bubble-point iteration failed to find distinct liquid and vapor phases")
end