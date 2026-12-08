# Binary bubble point at fixed temperature and liquid composition.
# The unknowns are log vapor molar density and vapor log mole ratio.
# Pressure is supplied by the vapor EOS and the liquid density is
# inverted on a fixed mechanically stable branch at every iteration.

@inline function _logistic_pair(w)
    if w >= 0.0
        z = exp(-w)
        return (inv(1.0 + z), z / (1.0 + z))
    else
        z = exp(w)
        return (z / (1.0 + z), inv(1.0 + z))
    end
end

@inline _logratio(x) = log(x[1]) - log(x[2])

function _bubble_failure()
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false)
end

function _bubble_trial(p, x, cl, branch, logrv, w, mixed)
    isfinite(logrv) && isfinite(w) || return nothing
    -700.0 < logrv < 700.0 || return nothing
    mixed && abs(w) > 700.0 && return nothing

    y = mixed ? _logistic_pair(w) : x
    rv = exp(logrv)
    cv = _curve(p, y)
    ev = rv * cv.b
    0.0 < ev < ETA_MAX || return nothing
    av, zv = _eos(cv, ev)
    target = rv * (1.0 + zv)
    isfinite(target) && target > 0.0 || return nothing
    Dv = _stiffness(cv, ev)
    isfinite(Dv) && Dv > 0.0 || return nothing

    el = _invert(cl, branch, target)
    el === nothing && return nothing
    rl = el / cl.b
    ratio = rv / rl
    0.0 < ratio < 1.0 - 1.0e-6 || return nothing
    Dl = _stiffness(cl, el)
    isfinite(Dl) && Dl > 0.0 || return nothing
    al, zl = _eos(cl, el)

    axl = 0.0
    axv = 0.0
    zxl = 0.0
    zxv = 0.0
    delta = 0.0
    mixing = 0.0
    diff = 0.0
    if mixed
        axl, zxl = _composition_derivatives(p, x, rl)
        axv, zxv = _composition_derivatives(p, y, rv)
        delta = y[1] - x[1]
        mixing = y[1] * (log(y[1]) - log(x[1])) +
                 y[2] * (log(y[2]) - log(x[2]))
        diff = w - _logratio(x) + axv - axl
    end

    # The vapor-weighted mean and difference of log fugacity residuals.
    # The common pressure cancels from these expressions.
    avg = logrv - log(rl) + mixing + av + zv - al - zl - delta * axl
    r1 = avg + y[2] * diff
    r2 = avg - y[1] * diff
    residual = max(abs(r1), abs(r2))
    merit = residual / (1.0 - ratio)
    all(isfinite, (avg, diff, merit, zxl, zxv)) || return nothing

    return (rv=rv, rl=rl, y=y, ev=ev, el=el, cv=cv, target=target,
            ratio=ratio, delta=delta, Dl=Dl, Dv=Dv, zxl=zxl,
            zxv=zxv, avg=avg, diff=diff, merit=merit,
            residual=residual)
end

# Check local compositional stability at constant pressure.
function _stable_composition(p, x, rho, D, zx)
    curvature = _composition_curvature(p, x, rho)
    f = x[1] * x[2]
    return D * (1.0 + f * curvature) - f * zx^2 > 0.0
end

function _finish_bubble(p, x, cl, t, mixed)
    t.ratio < 1.0 - 1.0e-5 || return nothing
    t.residual <= 2.0e-9 || return nothing
    _pressure_ok(cl, t.el, t.target) || return nothing
    _pressure_ok(t.cv, t.ev, t.target) || return nothing

    # Exclude convergence to a second liquid instead of the vapor root.
    evfirst = _first_root(t.cv, t.target)
    evfirst === nothing && return nothing
    abs(evfirst - t.ev) <= 2.0e-7 * max(t.ev, 1.0e-12) || return nothing
    if mixed
        _stable_composition(p, x, t.rl, t.Dl, t.zxl) || return nothing
        _stable_composition(p, t.y, t.rv, t.Dv, t.zxv) || return nothing
    end

    P = t.target * R * p.T
    isfinite(P) && P > 0.0 || return nothing
    y = [t.y[1], t.y[2]]
    y ./= sum(y)
    return (P_Pa=P, y_vapor=y, rho_liquid_mol_m3=t.rl,
            rho_vapor_mol_m3=t.rv, converged=true)
end

function _refine_bubble(p, x, cl, branch, logrv, w, mixed)
    t = _bubble_trial(p, x, cl, branch, logrv, w, mixed)
    t === nothing && return nothing
    for iteration in 1:70
        if t.merit <= 5.0e-10
            return _finish_bubble(p, x, cl, t, mixed)
        end

        # Eliminate d(log rho_l) by differentiating pressure equality.
        # Gibbs-Duhem then makes the vapor-weighted residual especially
        # simple. The second equation is the difference of chemical
        # potentials and determines the composition correction.
        C = 1.0 - t.ratio * (1.0 + t.delta * t.zxl / t.Dl)
        isfinite(C) && abs(C) > 1.0e-13 || return nothing
        dp = -t.avg / C
        if mixed
            f = t.y[1] * t.y[2]
            axx = _composition_curvature(p, t.y, t.rv)
            B = 1.0 + f * axx
            det = t.Dv * B - f * t.zxv^2
            isfinite(det) && abs(det) > 1.0e-13 || return nothing
            rhs = -t.diff + t.zxl * t.ratio * dp / t.Dl
            dl = (B * dp - f * t.zxv * rhs) / det
            dw = (t.Dv * rhs - t.zxv * dp) / det
        else
            dl = dp / t.Dv
            dw = 0.0
        end

        all(isfinite, (dl, dw)) || return nothing
        scale = max(1.0, abs(dl) / 2.0, abs(dw) / 4.0)
        dl /= scale
        dw /= scale
        accepted = false
        step = 1.0
        for backtrack in 1:25
            lnew = logrv + step * dl
            wnew = w + step * dw
            trial = _bubble_trial(p, x, cl, branch, lnew, wnew, mixed)
            if trial !== nothing &&
               (trial.merit < t.merit * (1.0 - 1.0e-4 * step) ||
                trial.merit <= 5.0e-10)
                logrv = lnew
                w = wnew
                t = trial
                accepted = true
                break
            end
            step *= 0.5
        end
        if !accepted
            if t.merit < 2.0e-8 && t.residual <= 2.0e-9
                return _finish_bubble(p, x, cl, t, mixed)
            end
            return nothing
        end
    end
    return nothing
end

# At a given liquid density, estimate the vapor partial densities
# by neglecting vapor residual chemical potentials.
function _ideal_seed(p, x, cl, el, mixed)
    rl = el / cl.b
    al, zl = _eos(cl, el)
    if mixed
        ax = first(_composition_derivatives(p, x, rl))
        l1 = log(x[1]) + x[2] * ax
        l2 = log(x[2]) - x[1] * ax
        lm = max(l1, l2)
        lsum = lm + log(exp(l1 - lm) + exp(l2 - lm))
        return log(rl) + al + zl + lsum, l1 - l2
    else
        return log(rl) + al + zl, 0.0
    end
end

function _bubble_on_branch(p, x, cl, branch, mixed)
    branch.pmax > 0.0 || return nothing

    # For ordinary subcritical liquids the zero-pressure liquid limit
    # supplies a useful estimate over a wide range of vapor pressures.
    if branch.lo > 0.0 && branch.pmin <= 0.0
        el = _invert(cl, branch, 0.0)
        if el !== nothing && el > 0.0
            lr, w = _ideal_seed(p, x, cl, el, mixed)
            for shift in (0.0, -0.7, 0.5, -2.0, -4.0)
                ans = _refine_bubble(p, x, cl, branch, lr + shift, w, mixed)
                ans !== nothing && return ans
            end
        end
    end

    # Positive liquid spinodal pressures and mixtures containing a
    # supercritical component need additional starting states. Scan
    # dimensionless pressure increments above the lower branch limit.
    base = max(branch.pmin, 0.0)
    increments = (0.002, 0.01, 0.025, 0.05, 0.08, 0.12, 0.18,
                  0.26, 0.4, 0.7, 1.2, 0.0002, 0.00001, 0.0000001)
    for increment in increments
        target = base + increment / cl.b
        target < branch.pmax || continue
        el = _invert(cl, branch, target)
        el === nothing && continue
        el > 0.0 || continue
        rl = el / cl.b
        if branch.lo == 0.0 && el < 0.035
            continue
        end

        lr0, w0 = _ideal_seed(p, x, cl, el, mixed)
        if isfinite(lr0) && lr0 < log(rl)
            ans = _refine_bubble(p, x, cl, branch, lr0, w0, mixed)
            ans !== nothing && return ans
        end
        wx = mixed ? _logratio(x) : 0.0
        if mixed
            direction = w0 >= wx ? 1.0 : -1.0
            guesses = (w0, 0.5 * (wx + w0), wx + 2.0 * direction,
                       wx + 0.35 * direction, wx + 5.0 * direction,
                       wx - 1.0 * direction, wx)
        else
            guesses = (0.0,)
        end
        for w in guesses
            isfinite(w) && abs(w) < 700.0 || continue
            y = mixed ? _logistic_pair(w) : x
            cv = _curve(p, y)
            ev = _first_root(cv, target)
            ev === nothing && continue
            rv = ev / cv.b
            0.0 < rv < rl * (1.0 - 1.0e-5) || continue
            ans = _refine_bubble(p, x, cl, branch, log(rv), w, mixed)
            ans !== nothing && return ans
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Find an isothermal binary vapor-liquid bubble point by equality of
component fugacities and pressure. Pure-composition endpoints are
supported. Failure to find a distinct two-phase solution returns
`converged=false` with NaN numerical fields.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    p, x = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    p.n == 2 || throw(DimensionMismatch("Bubble point requires two components"))
    _pair(molar_mass_g_mol, p.n, "Molar mass in g/mol")
    mixed = x[1] > 0.0 && x[2] > 0.0
    cl = _curve(p, x)
    branches = _branches(cl)
    isempty(branches) && return _bubble_failure()

    # A pure endpoint needs two distinct density branches.
    if !mixed && length(branches) == 1
        return _bubble_failure()
    end

    for i in length(branches):-1:1
        branch = branches[i]
        if length(branches) > 1 && branch.lo == 0.0
            continue
        end
        result = _bubble_on_branch(p, x, cl, branch, mixed)
        result !== nothing && return result
    end
    return _bubble_failure()
end