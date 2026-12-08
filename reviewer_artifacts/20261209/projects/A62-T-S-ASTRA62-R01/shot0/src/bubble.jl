# Two log partial-density variables are used:
# u_i = log(b_liquid * rho_vapor * y_i / x_i).
# Their limiting values also remain meaningful when one x_i is zero.
#
# At common pressure, equality of fugacities reduces to
# u_i = log(eta_liquid) + mu_i^res,L/RT - mu_i^res,V/RT.
# This eliminates the liquid density through a bracketed pressure solve
# and avoids large liquid fugacity coefficients at very low pressures.

function _bubble_trial(ctx, u)
    x = ctx.x
    w1 = x[1] == 0.0 ? 0.0 : x[1] * exp(u[1])
    w2 = x[2] == 0.0 ? 0.0 : x[2] * exp(u[2])
    v = w1 + w2
    isfinite(v) && v > 0.0 || return nothing

    y = (w1 / v, w2 / v)
    cv = _mix(ctx.f, ctx.T, y)
    ev = v * cv.b / ctx.cl.b
    0.0 < ev < ETA_MAX || return nothing

    zv = 1.0 + _zres(cv, ev)
    isfinite(zv) && zv > 0.0 || return nothing
    _slope(cv, ev) > 0.0 || return nothing

    # Pressure expressed using the liquid mixture's volume scale.
    p = v * zv
    isfinite(p) && ctx.pmin < p < ctx.pmax || return nothing
    el = _density_root(ctx.cl, ctx.branch, p)
    el > 0.0 || return nothing

    # The identical-state solution must not count as phase equilibrium.
    gap = 1.0 - v / el
    gap > 1.0e-6 || return nothing

    cxv = _composition_mix(ctx.f, ctx.T, y)
    mul = _chemical(ctx.cl, ctx.cxl, x, el, p / el - 1.0)
    muv = _chemical(cv, cxv, y, ev, zv - 1.0)

    # Scale out the vanishing density difference near a trivial root.
    F1 = (log(el) + mul[1] - muv[1] - u[1]) / gap
    F2 = (log(el) + mul[2] - muv[2] - u[2]) / gap
    err = max(abs(F1), abs(F2))
    isfinite(err) || return nothing

    return (F=(F1, F2), err=err, p=p, y=y,
            el=el, ev=ev, v=v, gap=gap, cv=cv)
end

@inline function _shift(u, i, h)
    return i == 1 ? (u[1] + h, u[2]) : (u[1], u[2] + h)
end

# A central Jacobian is used whenever both perturbations are admissible.
# Close to a spinodal, use the available one-sided perturbation.
function _bubble_column(ctx, u, current, i)
    h = 2.0e-5
    for iteration in 1:8
        plus = _bubble_trial(ctx, _shift(u, i, h))
        minus = _bubble_trial(ctx, _shift(u, i, -h))
        if plus !== nothing && minus !== nothing
            return ((plus.F[1] - minus.F[1]) / (2.0 * h),
                    (plus.F[2] - minus.F[2]) / (2.0 * h))
        elseif plus !== nothing
            return ((plus.F[1] - current.F[1]) / h,
                    (plus.F[2] - current.F[2]) / h)
        elseif minus !== nothing
            return ((current.F[1] - minus.F[1]) / h,
                    (current.F[2] - minus.F[2]) / h)
        end
        h *= 0.2
    end
    return nothing
end

function _bubble_step(ctx, u, current, direction)
    size_step = max(abs(direction[1]), abs(direction[2]))
    isfinite(size_step) && size_step > 0.0 || return nothing
    scale = min(1.0, 3.0 / size_step)
    for iteration in 1:28
        unew = (u[1] + scale * direction[1],
                u[2] + scale * direction[2])
        trial = _bubble_trial(ctx, unew)
        if trial !== nothing && trial.err < current.err
            return (unew, trial)
        end
        scale *= 0.5
    end
    return nothing
end

function _bubble_newton(ctx, initial)
    u = initial
    current = _bubble_trial(ctx, u)
    current === nothing && return nothing

    for iteration in 1:60
        if current.err <= 2.0e-10
            # The vapor must be on the branch connected to zero density.
            vapor_branch = first(_branches(current.cv))
            current.ev <= vapor_branch[2] + 5.0e-12 || return nothing
            _slope(ctx.cl, current.el) > 0.0 || return nothing
            return current
        end

        col1 = _bubble_column(ctx, u, current, 1)
        col2 = _bubble_column(ctx, u, current, 2)
        next = nothing

        if col1 !== nothing && col2 !== nothing
            a, c = col1
            b, d = col2
            det = a * d - b * c
            F1, F2 = current.F
            if isfinite(det) && abs(det) > 1.0e-14 *
                    max(1.0, abs(a * d), abs(b * c))
                direction = ((b * F2 - d * F1) / det,
                             (c * F1 - a * F2) / det)
                next = _bubble_step(ctx, u, current, direction)
            end
        end

        # Successive substitution is a useful fallback in dilute vapor.
        if next === nothing
            direction = (current.F[1] * current.gap,
                         current.F[2] * current.gap)
            next = _bubble_step(ctx, u, current, direction)
        end
        next === nothing && return nothing
        u, current = next
    end
    return nothing
end

# Normalize x_i exp(offset_i) without overflowing at large volatility
# contrasts. Return both vapor composition and log(y_i/x_i).
function _vapor_guess(x, offset)
    shift = x[1] == 0.0 ? 0.0 :
            (x[2] == 0.0 ? offset : max(offset, 0.0))
    w1 = x[1] == 0.0 ? 0.0 : x[1] * exp(offset - shift)
    w2 = x[2] == 0.0 ? 0.0 : x[2] * exp(-shift)
    total = w1 + w2
    normlog = shift + log(total)
    return (w1 / total, w2 / total), (offset - normlog, -normlog)
end

function _bubble_result(ctx, solution)
    P = solution.p * R * ctx.T / ctx.cl.b
    rhol = solution.el / ctx.cl.b
    rhov = solution.v / ctx.cl.b
    y = [solution.y[1], solution.y[2]]
    y ./= sum(y)

    all(isfinite, (P, rhol, rhov)) && all(isfinite, y) &&
        P > 0.0 && rhol > rhov > 0.0 ||
        error("Invalid converged bubble-point quantities")

    return (P_Pa=P,
            y_vapor=y,
            rho_liquid_mol_m3=rhol,
            rho_vapor_mol_m3=rhov,
            converged=true)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary bubble point by matching component
fugacities on distinct liquid and vapor density branches. The returned
vapor composition follows the input component order. Pure-composition
endpoints are allowed. Raise an error if coexistence cannot be resolved.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    f, x = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    f.n == 2 || throw(ArgumentError("bubble_point requires two components"))
    _parameter_pair(molar_mass_g_mol, 2, "molar_mass_g_mol")

    cl = _mix(f, T, x)
    cxl = _composition_mix(f, T, x)
    liquid_branches = _branches(cl)
    branch = last(liquid_branches)
    lo, hi = branch
    pmin = max(0.0, _p(cl, lo))
    pmax = _p(cl, hi)
    pmax > pmin ||
        error("No positive-pressure liquid branch is available")

    ctx = (f=f, T=T, x=x, cl=cl, cxl=cxl,
           branch=branch, pmin=pmin, pmax=pmax)

    if length(liquid_branches) == 1 &&
       (x[1] == 0.0 || x[2] == 0.0 ||
        (f.m[1] == f.m[2] && f.sigma[1] == f.sigma[2] &&
         f.energy[1] == f.energy[2] && f.k == 0.0))
        error("No distinct vapor and liquid branches at this temperature")
    end

    # Estimate liquid chemical potentials at the low-pressure end of
    # the dense branch. For a monotonic isotherm use a dense trial state.
    anchor = if lo == 0.0
        min(0.24, 0.8 * hi)
    elseif pmin == 0.0
        _density_root(cl, branch, 0.0)
    else
        lo
    end

    anchor > 0.0 || error("Could not initialize the liquid state")
    mu0 = _chemical(cl, cxl, x, anchor, _zres(cl, anchor))
    all(isfinite, mu0) || error("Nonfinite liquid chemical potentials")
    ideal = (log(anchor) + mu0[1], log(anchor) + mu0[2])

    # First attempt uses the zero-density vapor limit directly.
    solution = _bubble_newton(ctx, ideal)
    solution !== nothing && return _bubble_result(ctx, solution)

    # Additional starts bracket the accessible vapor pressure for a
    # sequence of volatility estimates, including reversed volatility.
    contrast = mu0[1] - mu0[2]
    offsets = (contrast, 1.5 * contrast, 0.65 * contrast,
               0.0, 2.0, -2.0, 4.5, -4.5, 8.0, -8.0)

    p_est = (x[1] == 0.0 ? 0.0 : x[1] * exp(ideal[1])) +
            (x[2] == 0.0 ? 0.0 : x[2] * exp(ideal[2]))

    for offset in offsets
        isfinite(offset) || continue
        y, logratio = _vapor_guess(x, offset)
        cv = _mix(f, T, y)
        vb = first(_branches(cv))
        scale = cl.b / cv.b

        upper = min(pmax, _p(cv, vb[2]) * scale)
        upper > pmin || continue
        if vb[2] > 0.30
            soft_upper = _p(cv, 0.25) * scale
            if soft_upper > pmin
                upper = min(upper, soft_upper)
            end
        end

        width = upper - pmin
        width > 0.0 || continue
        guess = isfinite(p_est) ? p_est : pmin + 0.5 * width
        lower_guess = pmin == 0.0 ? 1.0e-12 * width : pmin + 0.03 * width
        guess = clamp(guess, lower_guess, pmin + 0.92 * width)

        for pstart in (guess, pmin + 0.35 * width,
                       pmin + 0.80 * width, pmin + 0.06 * width)
            pv = pstart / scale
            0.0 < pv < _p(cv, vb[2]) || continue
            ev = _density_root(cv, vb, pv)
            v = ev * scale
            v > 0.0 || continue
            initial = (log(v) + logratio[1], log(v) + logratio[2])
            solution = _bubble_newton(ctx, initial)
            solution !== nothing && return _bubble_result(ctx, solution)
        end

        # At an endpoint, changing the volatility estimate leaves the
        # vapor composition unchanged.
        (x[1] == 0.0 || x[2] == 0.0) && break
    end

    error("Bubble-point solve failed to find distinct phases with equal fugacities")
end