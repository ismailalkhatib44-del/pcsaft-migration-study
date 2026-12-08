# Binary vapor-liquid equilibrium at prescribed liquid composition.
#
# Unknowns are log(rhoL), log(rhoV), and the shift u in the vapor
# log mole-fraction ratio relative to the liquid. A pressure equation
# and two independent chemical-potential equations are solved together.
# This formulation permits intermediate liquid pressures near zero
# without taking their logarithms.

@inline _endpoint(x) = x[1] == 0.0 || x[2] == 0.0

function _shift(x, u)
    _endpoint(x) && return x
    r = log(x[1]) - log(x[2]) + u
    a = exp(-abs(r))
    den = 1 + a
    return r >= 0 ? (1 / den, a / den) : (a / den, 1 / den)
end

# sum_i y_i log(x_i/y_i), with finite limiting values at pure endpoints.
@inline function _mixlog(x, y, u)
    _endpoint(x) && return 0.0
    if u >= 0
        return log(x[1] + x[2] * exp(-u)) + y[2] * u
    else
        return log(x[2] + x[1] * exp(u)) - y[1] * u
    end
end

# Derivative of ax with respect to a log-odds shift at fixed density.
# The primary composition derivative itself uses complex step.
function _daxdu(c, t, x, rho)
    _endpoint(x) && return 0.0
    h = 5.0e-5
    ap = _ax(c, t, _shift(x, h), rho)
    am = _ax(c, t, _shift(x, -h), rho)
    return (ap - am) / (2 * h)
end

function _trial(c, t, x, sl, el, rv, u)
    isfinite(el) && 0 < el < ETA_MAX || return nothing
    isfinite(rv) && rv > 0 || return nothing
    isfinite(u) && abs(u) < 700 || return nothing
    rl = el / sl.scale
    q = rv / rl
    0 < q < 0.99999 || return nothing
    y = _shift(x, u)
    sv = _mix(c, t, y)
    ev = rv * sv.scale
    0 < ev < ETA_MAX || return nothing
    zl = 1 + _zr(sl, el)
    zv = 1 + _zr(sv, ev)
    dl = _slope(sl, el)
    dv = _slope(sv, ev)
    zv > 0 && dl > 0 && dv > 0 || return nothing
    al = _helm(sl, el)
    av = _helm(sv, ev)
    if _endpoint(x)
        axl, zxl = 0.0, 0.0
        axv, zxv = 0.0, 0.0
    else
        axl, zxl = _ax_zx(c, t, x, rl)
        axv, zxv = _ax_zx(c, t, y, rv)
    end

    # rp is the pressure mismatch divided by rhoL*RT.
    # rg is the y-weighted chemical-potential mismatch minus rp.
    # rd is the difference of the component chemical-potential mismatches.
    rp = zl - q * zv
    rg = -log(q) + _mixlog(x, y, u) + al - av +
         (q - 1) * zv + (y[1] - x[1]) * axl
    rd = axl - axv - u
    residual = max(abs(rp), abs(rg), abs(rd))
    merit = residual / (1 - q)
    all(isfinite, (merit, dl, dv, zxl, zxv, zv)) || return nothing
    return (el=el, rv=rv, u=u, y=y, q=q, ev=ev, zv=zv,
            dl=dl, dv=dv, zxl=zxl, zxv=zxv,
            rp=rp, rg=rg, rd=rd, residual=residual, merit=merit)
end

@inline function _det(a, b, c)
    return a[1] * (b[2] * c[3] - b[3] * c[2]) -
           b[1] * (a[2] * c[3] - a[3] * c[2]) +
           c[1] * (a[2] * b[3] - a[3] * b[2])
end

function _bubble_step(c, t, x, f)
    q = f.q
    w = f.y[1] * f.y[2]
    dax = _daxdu(c, t, f.y, f.rv)
    # Mixed derivatives obey rho*d(ax)/drho = dZ/dx.
    # These tuples are the columns of the three by three Jacobian.
    a = (f.dl - f.rp,
         f.rp + (f.y[1] - x[1]) * f.zxl,
         f.zxl)
    b = (-q * f.dv, (q - 1) * f.dv, -f.zxv)
    d = (-q * w * f.zxv,
         w * (f.rd + (q - 1) * f.zxv),
         -1 - dax)
    rhs = (-f.rp, -f.rg, -f.rd)
    det = _det(a, b, d)
    isfinite(det) && det != 0 || return nothing
    step = (_det(rhs, b, d) / det,
            _det(a, rhs, d) / det,
            _det(a, b, rhs) / det)
    all(isfinite, step) || return nothing
    return step
end

function _bubble_newton(c, t, x, sl, el, rv, u)
    f = _trial(c, t, x, sl, el, rv, u)
    f === nothing && return nothing
    for iter in 1:80
        if f.merit < 3.0e-11 && f.residual < 3.0e-12
            return f
        end
        step = _bubble_step(c, t, x, f)
        step === nothing && return nothing
        factor = 1 / max(1.0, abs(step[1]) / 0.35,
                         abs(step[2]) / 2.5, abs(step[3]) / 4.0)
        accepted = false
        for backtrack in 1:26
            enew = f.el * exp(factor * step[1])
            rnew = f.rv * exp(factor * step[2])
            unew = f.u + factor * step[3]
            trial = _trial(c, t, x, sl, enew, rnew, unew)
            if trial !== nothing && trial.merit < f.merit
                f = trial
                accepted = true
                break
            end
            factor *= 0.5
        end
        if !accepted
            return f.merit < 1.0e-9 && f.residual < 1.0e-10 ? f : nothing
        end
    end
    return nothing
end

# Mechanical stability is checked by the Newton iteration. This additional
# condition tests the curvature of Gibbs energy along the composition axis.
function _composition_stable(c, t, x, rho, slope, zx)
    _endpoint(x) && return true
    curvature = 1 + _daxdu(c, t, x, rho) - x[1] * x[2] * zx^2 / slope
    return isfinite(curvature) && curvature >= -1.0e-7
end

# Re-invert both phases at the vapor pressure. This excludes a spurious
# intermediate density branch and checks the final fugacity equalities
# using the same density convention as evaluate_state.
function _finish_bubble(c, t, x, sl, branches, f)
    f === nothing && return nothing
    f.q < 0.9999 || return nothing
    y = f.y
    sv = _mix(c, t, y)
    p = f.rv * R * t * f.zv
    isfinite(p) && p > 0 || return nothing
    tl = p * sl.scale / (R * t)
    tv = p * sv.scale / (R * t)
    lr = _roots(sl, tl, branches)
    vr = _roots(sv, tv, _branches(sv))
    (isempty(lr) || isempty(vr)) && return nothing
    el = last(lr)
    ev = first(vr)
    rl = el / sl.scale
    rv = ev / sv.scale
    rl > rv && abs(el - f.el) <= 2.0e-6 * el &&
        abs(ev - f.ev) <= 2.0e-6 * ev || return nothing
    dl = _slope(sl, el)
    dv = _slope(sv, ev)
    dl > 0 && dv > 0 || return nothing
    axl, zxl = _ax_zx(c, t, x, rl)
    axv, zxv = _ax_zx(c, t, y, rv)
    _composition_stable(c, t, x, rl, dl, zxl) || return nothing
    _composition_stable(c, t, y, rv, dv, zxv) || return nothing
    fl = _logphi(_helm(sl, el), tl / el, x, axl)
    fv = _logphi(_helm(sv, ev), tv / ev, y, axv)
    for i in 1:2
        if x[i] > 0
            y[i] > 0 || return nothing
            err = log(x[i]) + fl[i] - log(y[i]) - fv[i]
            isfinite(err) && abs(err) < 2.0e-7 || return nothing
        end
    end
    return (P_Pa=p, y_vapor=[y[1], y[2]],
            rho_liquid_mol_m3=rl, rho_vapor_mol_m3=rv, converged=true)
end

# Estimate vapor density from liquid chemical potentials with the
# vapor initially treated as ideal. All initial estimates use the EOS.
function _seed(c, t, x, sl, el, multiplier, forced_ratio)
    rl = el / sl.scale
    al = _helm(sl, el)
    zl = 1 + _zr(sl, el)
    ax = _endpoint(x) ? 0.0 : _ax(c, t, x, rl)
    isfinite(ax) && isfinite(al) && isfinite(zl) || return nothing
    u = clamp(multiplier * ax, -650.0, 650.0)
    y = _shift(x, u)
    sv = _mix(c, t, y)
    if _endpoint(x)
        logsum = 0.0
    else
        a = log(x[1]) + x[2] * ax
        b = log(x[2]) - x[1] * ax
        top = max(a, b)
        logsum = top + log(exp(a - top) + exp(b - top))
    end
    logq = al - 1 + clamp(zl, 0.0, 0.35) + logsum
    q = forced_ratio > 0 ? forced_ratio : exp(clamp(logq, -680.0, log(0.6)))
    rv = min(rl * q, 0.16 / sv.scale)
    # Start the vapor on an increasing, positive-pressure part of its isotherm.
    for iter in 1:50
        ev = rv * sv.scale
        if _slope(sv, ev) > 0 && 1 + _zr(sv, ev) > 0
            return (el, rv, u)
        end
        rv *= 0.6
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid equilibrium. The endpoint compositions
also give saturation of the present pure component. An unsuccessful search
returns converged=false and NaN numerical outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    t = _positive(T_K, "temperature")
    c = _model(m, sigma_A, epsilon_K, kij)
    c.n == 2 || throw(ArgumentError("bubble_point requires two components"))
    _parameter(molar_mass_g_mol, 2, "molar_mass_g_mol")
    x = _composition(x_liquid, 2)
    sl = _mix(c, t, x)
    branches = _branches(sl)
    seeds = Float64[]

    # Start near the low-pressure end of each dense branch. On a
    # monotone isotherm, try a range of dense liquid packing fractions.
    for (lo, hi) in reverse(branches)
        _redp(sl, hi) > 0 || continue
        if lo > 0
            base = _redp(sl, lo) < 0 ? _invert(sl, lo, hi, 0.0) : lo
            isfinite(base) || continue
            room = hi - base
            room > 0 || continue
            push!(seeds, base + min(0.003, 0.1 * room))
            push!(seeds, base + min(0.025, 0.3 * room))
            push!(seeds, base + min(0.065, 0.5 * room))
        end
    end
    for e in (0.32, 0.25, 0.19, 0.38, 0.14, 0.43, 0.10, 0.48, 0.07)
        if _slope(sl, e) > 0
            push!(seeds, e)
        end
    end

    for (multiplier, ratio) in ((1.0, 0.0), (1.0, 0.08),
                                (0.65, 0.30), (1.3, 0.015),
                                (0.35, 0.55), (0.0, 0.12))
        for el in seeds
            seed = _seed(c, t, x, sl, el, multiplier, ratio)
            seed === nothing && continue
            f = _bubble_newton(c, t, x, sl, seed...)
            f === nothing && continue
            result = _finish_bubble(c, t, x, sl, branches, f)
            result === nothing || return result
        end
    end
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN, converged=false)
end