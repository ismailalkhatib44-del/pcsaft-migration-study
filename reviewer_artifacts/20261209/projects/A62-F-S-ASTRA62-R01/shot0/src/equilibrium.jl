# Binary isothermal vapor-liquid equilibrium.
#
# Unknowns are log liquid density, log vapor density, and the shift v
# in the vapor log mole ratio relative to the specified liquid.
# The pressure equation and two chemical-potential equations are
# solved together, so the iteration can also start away from a TP root.

function _vapor_composition(x, v)
    if x[1] == 0.0 || x[2] == 0.0
        return x, 0.0
    end
    a = log(x[1]) + v
    b = log(x[2])
    peak = max(a, b)
    u1 = exp(a-peak)
    u2 = exp(b-peak)
    total = u1 + u2
    return (u1/total, u2/total), peak + log(total)
end

# Composition curvature is needed only for the Newton Jacobian.
# Chemical potentials themselves use complex-step derivatives.
function _composition_curvature(T, y, par, rho)
    h = 1.0e-5
    if y[1] >= h && y[2] >= h
        yp = (y[1]+h, y[2]-h)
        ym = (y[1]-h, y[2]+h)
        ap, zp = _composition_derivatives(T, yp, par, rho)
        am, zm = _composition_derivatives(T, ym, par, rho)
        return (ap-am)/(2.0*h)
    end

    # One-sided second-order differentiation near a pure endpoint.
    step = y[1] < h ? h : -h
    y1 = (y[1]+step, y[2]-step)
    y2 = (y[1]+2.0*step, y[2]-2.0*step)
    a0, z0 = _composition_derivatives(T, y, par, rho)
    a1, z1 = _composition_derivatives(T, y1, par, rho)
    a2, z2 = _composition_derivatives(T, y2, par, rho)
    return (-3.0*a0 + 4.0*a1 - a2)/(2.0*step)
end

function _bubble_trial(T, x, par, gl, el, rv, v, liquid_interval)
    lo, hi = liquid_interval
    (isfinite(el) && isfinite(rv) && isfinite(v)) || return nothing
    (lo < el < hi && rv > 0.0) || return nothing
    rl = el/gl.b
    ratio = rv/rl
    (0.0 < ratio < 1.0 - 1.0e-8) || return nothing
    y, lognorm = _vapor_composition(x, v)
    gv = _mixture(T, y, par)
    ev = rv*gv.b
    (0.0 < ev < ETA_MAX) || return nothing

    zl = 1.0 + _zres(gl, el)
    zv = 1.0 + _zres(gv, ev)
    al = _energy(gl, el)
    av = _energy(gv, ev)
    pure = x[1] == 0.0 || x[2] == 0.0
    if pure
        sl, zxl = 0.0, 0.0
        sv, zxv = 0.0, 0.0
    else
        sl, zxl = _composition_derivatives(T, x, par, rl)
        sv, zxv = _composition_derivatives(T, y, par, rv)
    end

    # f0 = (P_liquid-P_vapor)/(rho_liquid RT).
    # F is the vapor-weighted average of the chemical-potential
    # differences, D their component-to-component difference.
    f0 = zl - ratio*zv
    D = pure ? 0.0 : v + sv - sl
    mixterm = pure ? 0.0 : y[1]*v - lognorm - (y[1]-x[1])*sl
    F = log(ratio) + av - al + zv - zl + mixterm
    f1 = F + y[2]*D
    f2 = F - y[1]*D
    merit = max(abs(f0), abs(f1), abs(f2))
    isfinite(merit) || return nothing

    return (el=el, ev=ev, rl=rl, rv=rv, v=v, y=y, gv=gv,
            ratio=ratio, zl=zl, zv=zv, zxl=zxl, zxv=zxv,
            f0=f0, F=F, D=D, merit=merit, pure=pure)
end

# Eliminate the liquid-density increment analytically. The identities
# d(a_x)/d(log rho) = Z_x and d(log rho+a+Z-1)/d(log rho)
# = d(rho*Z)/d(rho) follow from a single Helmholtz potential.
function _bubble_step(T, x, par, gl, t)
    dl = _slope(gl, t.el)
    dvapor = _slope(t.gv, t.ev)
    r = t.ratio
    diff = t.y[1] - x[1]
    denom = dl*(1.0-r) - r*diff*t.zxl
    (isfinite(denom) && abs(denom) > 1.0e-15) || return nothing

    ul = -(t.f0 + r*t.F)/denom
    rhs = -t.F + (dl + diff*t.zxl)*ul

    if t.pure
        abs(dvapor) > 1.0e-15 || return nothing
        uv = rhs/dvapor
        shift = 0.0
    else
        w = t.y[1]*t.y[2]
        axx = _composition_curvature(T, t.y, par, t.rv)
        h = 1.0 + w*axx
        det = dvapor*h - w*t.zxv^2
        (isfinite(det) && abs(det) > 1.0e-15) || return nothing
        rhs2 = -t.D + t.zxl*ul
        uv = (h*rhs - w*t.zxv*rhs2)/det
        shift = (dvapor*rhs2 - t.zxv*rhs)/det
    end

    all(isfinite, (ul, uv, shift)) || return nothing
    return (ul, uv, shift)
end

function _validated_bubble(T, x, par, gl, t, liquid_interval)
    t.ratio < 1.0 - 1.0e-5 || return nothing
    t.zv > 0.0 || return nothing
    _slope(gl, t.el) > 0.0 || return nothing
    _slope(t.gv, t.ev) > 0.0 || return nothing
    vapor_intervals = _branches(t.gv)
    isempty(vapor_intervals) && return nothing
    vapor_interval = first(vapor_intervals)
    t.ev <= vapor_interval[2] + 1.0e-10 || return nothing

    # Re-establish equal pressure with scalar branch solves, then
    # independently verify the fugacity equalities at that pressure.
    pRT = t.rv*t.zv
    pRT > 0.0 || return nothing
    el = _branch_root(gl, pRT*gl.b, liquid_interval)
    ev = _branch_root(t.gv, pRT*t.gv.b, vapor_interval)
    (isfinite(el) && isfinite(ev) && el > 0.0 && ev > 0.0) || return nothing
    rl = el/gl.b
    rv = ev/t.gv.b
    rv < rl*(1.0 - 1.0e-5) || return nothing
    zl = pRT/rl
    zv = pRT/rv
    (zl > 0.0 && zv > 0.0) || return nothing

    ga = _energy(gl, el) + zl - 1.0 - log(zl)
    gb = _energy(t.gv, ev) + zv - 1.0 - log(zv)
    if t.pure
        mismatch = abs(ga-gb)
    else
        sl, zxl = _composition_derivatives(T, x, par, rl)
        sv, zxv = _composition_derivatives(T, t.y, par, rv)
        y, lognorm = _vapor_composition(x, t.v)
        eq1 = t.v - lognorm + gb + y[2]*sv - ga - x[2]*sl
        eq2 = -lognorm + gb - y[1]*sv - ga + x[1]*sl
        mismatch = max(abs(eq1), abs(eq2))
    end
    (isfinite(mismatch) && mismatch < 2.0e-8) || return nothing
    p = pRT*R*T
    (isfinite(p) && p > 0.0) || return nothing
    return (P_Pa=p, y_vapor=[t.y[1], t.y[2]],
            rho_liquid_mol_m3=rl, rho_vapor_mol_m3=rv,
            converged=true)
end

function _bubble_newton(T, x, par, gl, interval, el, rv, v)
    t = _bubble_trial(T, x, par, gl, el, rv, v, interval)
    t === nothing && return nothing

    for iteration in 1:90
        step = _bubble_step(T, x, par, gl, t)
        step === nothing && return nothing
        ul, uv, shift = step
        if t.merit < 2.0e-10 &&
           max(abs(ul), abs(uv), abs(shift)) < 5.0e-8
            return _validated_bubble(T, x, par, gl, t, interval)
        end

        # Bound multiplicative density changes and log-odds changes.
        scale = max(1.0, abs(ul)/0.24, abs(uv)/1.6, abs(shift)/3.0)
        alpha = 1.0/scale
        accepted = false
        for backtrack in 1:22
            enew = t.el * exp(alpha*ul)
            rnew = t.rv * exp(alpha*uv)
            vnew = t.v + alpha*shift
            trial = _bubble_trial(T, x, par, gl, enew, rnew, vnew, interval)
            if trial !== nothing &&
               (trial.merit < t.merit*(1.0 - 1.0e-4*alpha) ||
                trial.merit < 2.0e-12)
                t = trial
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

# Initial vapor fugacities come from the liquid chemical potentials
# and a dilute vapor estimate. Subsequent starts cover denser vapors.
function _bubble_seed(T, x, par, gl, el)
    rl = el/gl.b
    a = _energy(gl, el)
    zr = _zres(gl, el)
    if x[1] == 0.0 || x[2] == 0.0
        v = 0.0
        logratio = a + zr
    else
        sl, zxl = _composition_derivatives(T, x, par, rl)
        v = sl
        y, lognorm = _vapor_composition(x, v)
        logratio = a + zr - x[1]*sl + lognorm
    end
    y, lognorm = _vapor_composition(x, v)
    gv = _mixture(T, y, par)
    rv = min(rl*exp(clamp(logratio, -600.0, 0.0)),
             0.085/gv.b, 0.60*rl)
    return rv, v
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Calculate the isothermal binary bubble point by equal pressure and
component fugacity. Pure endpoints of a binary composition are allowed.
A failed search returns converged=false and NaN numerical outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, par, n = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    n == 2 || throw(DimensionMismatch("bubble_point requires two components"))
    _positive_vector(molar_mass_g_mol, n, "molar mass")
    failure = (P_Pa=NaN, y_vapor=[NaN, NaN],
               rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
               converged=false)

    gl = _mixture(T, x, par)
    intervals = _branches(gl)
    isempty(intervals) && return failure
    interval = last(intervals)
    lo, hi = interval
    pmin = _reduced_pressure(gl, lo)
    pmax = _reduced_pressure(gl, hi)
    pmax > 0.0 || return failure

    seeds = Float64[]
    if lo > 0.0
        if pmin <= 0.0
            e0 = _branch_root(gl, 0.0, interval)
            if isfinite(e0)
                push!(seeds, max(e0, lo + 1.0e-6*(hi-lo)))
            end
        else
            push!(seeds, lo + min(0.012, 0.08*(hi-lo)))
        end
    else
        push!(seeds, min(0.28, 0.6*hi))
    end

    for w in (0.0002, 0.003, 0.015, 0.045, 0.10, 0.25)
        target = max(0.0, pmin) + w
        if target < pmax
            e = _branch_root(gl, target, interval)
            if isfinite(e) && e > max(lo, 0.045)
                push!(seeds, e)
            end
        end
    end
    for e in (0.38, 0.30, 0.23, 0.16, 0.11, 0.48)
        if lo < e < hi
            push!(seeds, e)
        end
    end

    for el in seeds
        lo < el < hi || continue
        rv, v = _bubble_seed(T, x, par, gl, el)
        result = _bubble_newton(T, x, par, gl, interval, el, rv, v)
        result === nothing || return result
    end

    # Near an elevated-pressure bubble the dilute estimate can be far
    # from the vapor root. Retry from several density ratios and
    # intermediate composition shifts without a volatility ordering.
    pure = x[1] == 0.0 || x[2] == 0.0
    for el in seeds
        lo < el < hi || continue
        rv0, v0 = _bubble_seed(T, x, par, gl, el)
        shifts = pure ? (0.0,) : (0.5*v0, v0, 0.2*v0, 1.5*v0)
        for v in shifts
            y, lognorm = _vapor_composition(x, v)
            gv = _mixture(T, y, par)
            for ev in (0.012, 0.055, 0.105, 0.155)
                rv = ev/gv.b
                rv < 0.95*el/gl.b || continue
                result = _bubble_newton(T, x, par, gl, interval, el, rv, v)
                result === nothing || return result
            end
        end
    end
    return failure
end