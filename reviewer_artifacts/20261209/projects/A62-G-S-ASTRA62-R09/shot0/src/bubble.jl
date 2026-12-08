# Binary isothermal coexistence equations in log liquid density, log
# vapor density and vapor log mole-fraction ratio. These coordinates
# preserve positivity and make dilute vapor compositions accessible.

@inline function _fractions(t)
    if t >= 0.0
        a = exp(-t)
        return (1.0/(1.0+a), a/(1.0+a))
    else
        a = exp(t)
        return (a/(1.0+a), 1.0/(1.0+a))
    end
end

@inline function _logadd(a, b)
    return max(a,b) + log1p(exp(-abs(a-b)))
end

@inline function _composition_stable(d, x)
    w = x[1]*x[2]
    return d.slope > 0.0 &&
           d.slope*(1.0+w*d.axx) - w*d.cross*d.cross > 0.0
end

function _bubble_residual(f, T, x, cl, clx, rl, rv, t, endpoint)
    isfinite(rl) && isfinite(rv) && isfinite(t) || return nothing
    0.0 < rv < rl || return nothing
    abs(t) <= 700.0 || return nothing

    y = endpoint ? x : _fractions(t)
    cv = _mixture(f, T, y[1], y[2])
    ev = cv.b*rv
    el = cl.b*rl
    0.0 < ev < el < ETA_MAX || return nothing
    cvx = _composition_mixture(f, T, y)
    l = _phase_data(cl, clx, rl)
    v = _phase_data(cv, cvx, rv)

    # Equality of chemical potentials is expressed without log(Z).
    # This also permits a liquid iterate at a small negative pressure.
    common = log(rl)-log(rv) + (l.a-v.a) + (l.Z-v.Z)
    if endpoint
        f1 = common
        f2 = common
    else
        f1 = common + log(x[1])-log(y[1]) + x[2]*l.ax-y[2]*v.ax
        f2 = common + log(x[2])-log(y[2]) - x[1]*l.ax+y[1]*v.ax
    end
    ratio = rv/rl
    fp = l.Z-ratio*v.Z
    fg = y[1]*f1+y[2]*f2
    fd = f1-f2

    all(isfinite, (f1, f2, fp, fg, fd, l.slope, v.slope,
                   l.axx, v.axx, l.cross, v.cross)) || return nothing

    # Scaling by the phase separation discourages convergence to the
    # identically equal liquid and vapor solution.
    merit = max(abs(f1), abs(f2), abs(fp))/(1.0-ratio)
    return (l=l, v=v, cv=cv, y=y, ratio=ratio,
            fp=fp, fg=fg, fd=fd, merit=merit)
end

function _bubble_correction(s, x, endpoint)
    l, v, y = s.l, s.v, s.y
    r = s.ratio
    # Eliminate the vapor variables from pressure equality and the
    # vapor-composition-weighted chemical potential equation.
    a = l.slope + (y[1]-x[1])*l.cross
    den = l.slope-r*a
    abs(den) > 1.0e-15 || return nothing
    du = (r*s.fg-s.fp)/den
    w = s.fg+a*du
    if endpoint
        abs(v.slope) > 1.0e-15 || return nothing
        dv = w/v.slope
        dt = 0.0
    else
        yy = y[1]*y[2]
        h = 1.0+yy*v.axx
        det = v.slope*h-yy*v.cross*v.cross
        abs(det) > 1.0e-15 || return nothing
        b = s.fd+l.cross*du
        dv = (h*w-yy*v.cross*b)/det
        dt = (v.slope*b-v.cross*w)/det
    end
    all(isfinite, (du, dv, dt)) || return nothing
    return (du, dv, dt)
end

function _bubble_valid(s, cl, intervals, x, rl, rv, T)
    s.ratio < 1.0-1.0e-5 || return false
    s.v.Z > 0.0 || return false
    _composition_stable(s.l, x) || return false
    _composition_stable(s.v, s.y) || return false
    p = rv*R*T*s.v.Z
    isfinite(p) && p > 0.0 || return false

    # Check branch identity independently of the Newton iteration.
    # The vapor must connect to the dilute branch and the liquid must
    # be on the outer dense branch.
    isempty(intervals) && return false
    s.l.eta >= last(intervals)[1] || return false
    vi = _increasing_intervals(s.cv)
    isempty(vi) && return false
    s.v.eta <= first(vi)[2] || return false
    ql = p*cl.b/(R*T)
    qv = p*s.cv.b/(R*T)
    lr = _density_roots(cl, ql, intervals)
    vr = _density_roots(s.cv, qv, vi)
    (isempty(lr) || isempty(vr)) && return false
    abs(last(lr)-cl.b*rl) <= 3.0e-7*cl.b*rl || return false
    abs(first(vr)-s.cv.b*rv) <= 3.0e-7*s.cv.b*rv || return false
    return true
end

function _bubble_attempt(f, T, x, cl, clx, intervals, rl, rv, t, endpoint)
    s = _bubble_residual(f, T, x, cl, clx, rl, rv, t, endpoint)
    s === nothing && return nothing
    for _ in 1:90
        ptol = 4.0e-11*abs(s.ratio*s.v.Z) +
               2.0e-14*max(1.0, abs(s.l.slope))
        if s.merit < 2.0e-10 && abs(s.fp) <= ptol
            _bubble_valid(s, cl, intervals, x, rl, rv, T) || return nothing
            p = rv*R*T*s.v.Z
            y = [s.y[1], s.y[2]]
            y ./= sum(y)
            return (P_Pa=p, y_vapor=y,
                    rho_liquid_mol_m3=rl, rho_vapor_mol_m3=rv,
                    converged=true)
        end
        step = _bubble_correction(s, x, endpoint)
        step === nothing && return nothing
        du, dv, dt = step
        scale = 1.0/max(1.0, abs(du)/0.4, abs(dv)/2.5, abs(dt)/4.0)

        accepted = false
        for _ in 1:24
            rln = rl*exp(scale*du)
            rvn = rv*exp(scale*dv)
            tn = t+scale*dt
            trial = _bubble_residual(f, T, x, cl, clx, rln, rvn, tn, endpoint)
            if trial !== nothing &&
               trial.merit < s.merit*(1.0-1.0e-4*scale)
                rl, rv, t = rln, rvn, tn
                s = trial
                accepted = true
                break
            end
            scale *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

# Estimate incipient vapor partial densities from the liquid chemical
# potentials with an ideal vapor. No critical-property correlations or
# component identities are needed.
function _ideal_vapor_seed(l, rl, x, endpoint)
    common = log(rl)+l.a+l.Z-1.0
    if endpoint
        return common, 0.0
    end
    a = log(x[1])+x[2]*l.ax
    b = log(x[2])-x[1]*l.ax
    return common+_logadd(a,b), clamp(a-b, -650.0, 650.0)
end

function _start_vapor(f, T, x, endpoint, t, rl, el, logrv, cap)
    y = endpoint ? x : _fractions(t)
    cv = _mixture(f, T, y[1], y[2])
    upper = min(0.82*rl, 0.85*el/cv.b, cap/cv.b)
    upper > 0.0 || return nothing
    rv = exp(min(logrv, log(upper)))
    isfinite(rv) && rv > 0.0 || return nothing
    for _ in 1:50
        d = _density_data(cv, rv*cv.b)
        if d.Z > 0.0 && d.slope > 0.0
            return rv
        end
        rv *= 0.65
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid coexistence at specified liquid
composition. Pure endpoints are accepted as binary compositions.
An error is raised if distinct stable branches cannot be established.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, f = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    f.n == 2 || throw(DimensionMismatch("bubble_point requires two components"))
    _positive_pair(molar_mass_g_mol, f.n, "molar mass")
    endpoint = x[1] == 0.0 || x[2] == 0.0
    cl = _mixture(f, T, x[1], x[2])
    clx = _composition_mixture(f, T, x)
    intervals = _increasing_intervals(cl)
    isempty(intervals) && error("no mechanically stable liquid branch")
    lo, hi = last(intervals)
    qmin = _qvalue(cl, lo)
    qmax = _qvalue(cl, hi)
    qmax > 0.0 || error("liquid branch has no positive pressure")

    # Estimate the dense liquid at zero pressure whenever this branch
    # exists. A positive-pressure minimum needs a seed above its turn.
    seeds = Float64[]
    if lo > 0.0 && qmin <= 0.0
        zeroeta = _branch_root(cl, 0.0, lo, hi)
        if zeroeta !== nothing && zeroeta > 0.0
            push!(seeds, zeroeta)
        end
    elseif lo > 0.0
        push!(seeds, min(lo+0.035, 0.5*(lo+hi)))
    end
    for e in (0.29, 0.22, 0.36, 0.17, 0.42, 0.13, 0.48)
        if lo < e < hi
            push!(seeds, e)
        end
    end
    if isempty(seeds)
        push!(seeds, 0.5*(lo+hi))
    end

    for e in seeds
        rl = e/cl.b
        l = _phase_data(cl, clx, rl)
        logrv, t = _ideal_vapor_seed(l, rl, x, endpoint)
        isfinite(logrv) && isfinite(t) || continue
        rv = _start_vapor(f, T, x, endpoint, t, rl, e, logrv, 0.085)
        rv === nothing && continue

        # Use the provisional pressure to improve the liquid density.
        # Retain the original seed as a second starting point.
        qguess = rv*cl.b
        if lo > 0.0 && qmin < qguess < qmax
            adjusted = _branch_root(cl, qguess, lo, hi)
            if adjusted !== nothing
                result = _bubble_attempt(f, T, x, cl, clx, intervals,
                                         adjusted/cl.b, rv, t, endpoint)
                result !== nothing && return result
            end
        end
        result = _bubble_attempt(f, T, x, cl, clx, intervals,
                                 rl, rv, t, endpoint)
        result !== nothing && return result
    end

    # Additional starting points cover high-pressure mixtures in which
    # an ideal vapor estimate is poor, including a supercritical solute.
    base_logit = endpoint ? 0.0 : log(x[1])-log(x[2])
    for e in seeds
        rl = e/cl.b
        l = _phase_data(cl, clx, rl)
        shifts = endpoint ? (0.0,) :
                 (0.5*l.ax, 2.0, -2.0, 5.0, -5.0, 0.0)
        for shift in shifts
            t = clamp(base_logit+shift, -650.0, 650.0)
            isfinite(t) || continue
            for fraction in (0.08, 0.35, 0.65)
                rv = _start_vapor(f, T, x, endpoint, t, rl, e,
                                  log(rl*fraction), 0.20)
                rv === nothing && continue
                result = _bubble_attempt(f, T, x, cl, clx, intervals,
                                         rl, rv, t, endpoint)
                result !== nothing && return result
            end
        end
    end
    error("no converged distinct vapor-liquid bubble point at the specified temperature and composition")
end