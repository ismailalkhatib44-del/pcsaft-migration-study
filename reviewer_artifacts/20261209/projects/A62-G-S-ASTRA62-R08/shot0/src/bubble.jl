# Binary isothermal phase equilibrium.
#
# Unknowns are log vapor molar density and log(y1/y2).
# The liquid density is eliminated by pressure inversion on its
# high-density branch. The two remaining equations equate chemical
# potentials. This formulation does not take logarithms of liquid Z
# near the zero-pressure liquid root.

@inline function _fractions(t)
    if t >= 0.0
        z = exp(-t)
        return (1.0/(1.0+z), z/(1.0+z))
    else
        z = exp(t)
        return (z/(1.0+z), 1.0/(1.0+z))
    end
end

@inline _logratio(x) = log(x[1]) - log(x[2])

function _bubble_context(f, T, x)
    liquid = _checked_mix(f, T, x)
    intervals = _branches(liquid)
    isempty(intervals) && return nothing
    pure = x[1] == 0.0 || x[2] == 0.0
    tx = pure ? 0.0 : _logratio(x)
    (f=f, T=T, x=x, pure=pure, tx=tx,
     liquid=liquid, liquid_x=_composition_mix(f, T, x),
     interval=last(intervals), nbranches=length(intervals))
end

# The residual vector is expressed in a vapor-composition-weighted
# mean and a component difference. Its Jacobian is the corresponding
# row transformation of the chemical-potential Jacobian at this iterate.
function _bubble_trial(ctx, u, t)
    if !(isfinite(u) && isfinite(t) && -700.0 < u < 700.0 &&
         -700.0 < t < 700.0)
        return nothing
    end

    y = ctx.pure ? ctx.x : _fractions(t)
    rv = exp(u)
    cvx = _composition_mix(ctx.f, ctx.T, y)
    ev = cvx.b.v*rv
    (0.0 < ev < ETA_MAX) || return nothing
    av = _partials(cvx, rv)
    Dv = _slope(av)
    Zv = 1.0 + av.r
    (isfinite(Dv) && Dv > 0.0 && isfinite(Zv) && Zv > 0.0) ||
        return nothing

    # Reduced pressure here is P/(RT), with units of mol/m^3.
    pr = rv*Zv
    target = ctx.liquid.b*pr
    el = _invert(ctx.liquid, ctx.interval, target)
    el === nothing && return nothing
    rl = el/ctx.liquid.b
    ratio = rv/rl
    (isfinite(ratio) && 0.0 < ratio < 1.0-1.0e-8) || return nothing
    al = _partials(ctx.liquid_x, rl)
    Dl = _slope(al)
    (isfinite(Dl) && Dl > 0.0) || return nothing

    x = ctx.x
    base = log(ratio) + (av.v+av.r) - (al.v+al.r)
    if ctx.pure
        rm = base
        rd = 0.0
        j11 = Dv*(1.0-ratio)
        j12 = 0.0
        j21 = 0.0
        j22 = 1.0
    else
        delta = y[1]-x[1]
        mixlog = y[1]*(log(y[1])-log(x[1])) +
                 y[2]*(log(y[2])-log(x[2]))
        rm = base + mixlog - delta*al.x
        rd = t-ctx.tx + av.x-al.x

        # av.rx is the composition derivative of Z at fixed density.
        # The liquid response follows from dP = RT*Dl*drho_l.
        yy = y[1]*y[2]
        h = al.rx/Dl
        factor = 1.0 - ratio*(1.0+delta*h)
        j11 = factor*Dv
        j12 = factor*yy*av.rx
        j21 = av.rx - ratio*Dv*h
        j22 = 1.0 + yy*(av.xx-ratio*av.rx*h)
    end

    error = max(abs(rm+y[2]*rd), abs(rm-y[1]*rd))
    all(isfinite, (error, j11, j12, j21, j22, pr)) || return nothing

    # Deflate the coincident-phase solution that exists for any
    # homogeneous state in an unconstrained equilibrium calculation.
    merit = error/(1.0-ratio)
    (rm=rm, rd=rd, j11=j11, j12=j12, j21=j21, j22=j22,
     error=error, merit=merit, y=y, rv=rv, rl=rl,
     ev=ev, el=el, pr=pr, ratio=ratio,
     av=av, al=al, Dv=Dv, Dl=Dl)
end

function _bubble_acceptable(ctx, s)
    s.error <= 2.0e-9 || return false
    1.0-s.ratio > 1.0e-5 || return false
    s.merit <= 2.0e-7 || return false
    s.ev < s.el || return false
    if !ctx.pure
        yy = s.y[1]*s.y[2]
        xx = ctx.x[1]*ctx.x[2]
        sv = 1.0 + yy*(s.av.xx-_sq(s.av.rx)/s.Dv)
        sl = 1.0 + xx*(s.al.xx-_sq(s.al.rx)/s.Dl)
        (sv > 0.0 && sl > 0.0) || return false
    end

    # Check that the candidate vapor is on the lowest stable branch.
    cv = _mix(ctx.f, ctx.T, s.y)
    roots = _roots(cv, cv.b*s.pr)
    isempty(roots) && return false
    abs(first(roots)-s.ev) <= 2.0e-7*max(s.ev, 1.0e-12) ||
        return false

    # Recheck the pressure equality independently of the Newton norm.
    pl = _reduced_pressure(ctx.liquid, s.el)/ctx.liquid.b
    tol = max(5.0e-8*s.pr,
              256.0*eps(Float64)*s.rl*max(1.0, abs(s.Dl)))
    abs(pl-s.pr) <= tol
end

function _bubble_newton(ctx, u, t)
    s = _bubble_trial(ctx, u, t)
    s === nothing && return nothing

    for iteration in 1:70
        if s.error < 2.0e-11 && s.merit < 2.0e-8
            return _bubble_acceptable(ctx, s) ? s : nothing
        end

        det = s.j11*s.j22 - s.j12*s.j21
        (!isfinite(det) || abs(det) < 1.0e-17) && break
        du = (-s.rm*s.j22+s.j12*s.rd)/det
        dt = (s.j21*s.rm-s.j11*s.rd)/det
        all(isfinite, (du, dt)) || break

        # Limit large steps in logarithmic coordinates and backtrack
        # whenever a trial leaves a stable branch.
        scale = max(1.0, abs(du)/3.0, abs(dt)/5.0)
        du /= scale
        dt /= scale
        accepted = false
        step = 1.0
        for line in 1:25
            un = u + step*du
            tn = ctx.pure ? 0.0 : t + step*dt
            candidate = _bubble_trial(ctx, un, tn)
            if candidate !== nothing &&
               candidate.merit < s.merit*(1.0-1.0e-4*step)
                u = un
                t = tn
                s = candidate
                accepted = true
                break
            end
            step *= 0.5
        end
        accepted || break
    end
    _bubble_acceptable(ctx, s) ? s : nothing
end

# Estimate ideal-vapor partial densities from the liquid chemical
# potentials. This also supplies composition guesses when a component
# has no pure-fluid saturation pressure at the requested temperature.
function _bubble_anchor(ctx)
    lo, hi = ctx.interval
    e0 = _invert(ctx.liquid, ctx.interval, 0.0)
    if e0 === nothing || e0 <= 1.0e-7
        e0 = clamp(max(0.24, lo+0.015), lo, hi)
    end
    rl = e0/ctx.liquid.b
    a = _partials(ctx.liquid_x, rl)
    if ctx.pure
        return (log(rl)+a.v+a.r, 0.0)
    end
    t = clamp(ctx.tx+a.x, -680.0, 680.0)
    y = _fractions(t)
    if y[1] >= y[2]
        u = log(rl)+a.v+a.r+ctx.x[2]*a.x+log(ctx.x[1])-log(y[1])
    else
        u = log(rl)+a.v+a.r-ctx.x[1]*a.x+log(ctx.x[2])-log(y[2])
    end
    (u, t)
end

function _bubble_result(ctx, s)
    (P_Pa=R*ctx.T*s.pr,
     y_vapor=[s.y[1], s.y[2]],
     rho_liquid_mol_m3=s.rl, rho_vapor_mol_m3=s.rv,
     equilibrium_error=s.error, converged=true)
end

function _bubble_failure()
    (P_Pa=NaN, y_vapor=[NaN, NaN],
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     equilibrium_error=Inf, converged=false)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary vapor-liquid bubble point using equality of
pressure and both component fugacities. Pure-composition endpoints are
supported. Failure to find distinct stable phases returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    f = _fluid(m, sigma_A, epsilon_K, kij)
    f.n == 2 || throw(DimensionMismatch("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    _pair(molar_mass_g_mol, 2, "molar_mass_g_mol")
    ctx = _bubble_context(f, T, x)
    ctx === nothing && return _bubble_failure()
    if ctx.pure && ctx.nbranches < 2
        return _bubble_failure()
    end

    u0, t0 = _bubble_anchor(ctx)
    all(isfinite, (u0, t0)) || return _bubble_failure()

    # Try the ideal-vapor estimate first, then explore lower and higher
    # vapor packing fractions and several composition estimates.
    if ctx.pure
        guesses = [0.0]
    else
        shift = t0-ctx.tx
        guesses = [t0, ctx.tx+0.65*shift, ctx.tx+0.35*shift,
                   ctx.tx+1.4*shift, ctx.tx, ctx.tx+2.0,
                   ctx.tx-2.0, ctx.tx+5.0, ctx.tx-5.0, 0.0]
    end

    for tg in unique(guesses)
        t = clamp(tg, -680.0, 680.0)
        y = ctx.pure ? x : _fractions(t)
        cv = _mix(f, T, y)
        logb = log(cv.b)
        initial = min(u0, log(0.075)-logb)
        starts = Float64[initial]
        for e in (0.003, 0.018, 0.045, 0.085, 0.13,
                  0.17, 0.215, 0.26, 0.0001)
            push!(starts, log(e)-logb)
        end

        # When the liquid spinodal pressure is positive, provide
        # additional seeds just above that pressure on the vapor branch.
        pmin = _reduced_pressure(ctx.liquid, ctx.interval[1]) /
               ctx.liquid.b
        if pmin > 0.0
            vapor_intervals = _branches(cv)
            if !isempty(vapor_intervals)
                for mult in (1.0001, 1.02, 1.15, 1.5)
                    ev = _invert(cv, first(vapor_intervals), cv.b*pmin*mult)
                    if ev !== nothing && ev > 0.0
                        push!(starts, log(ev)-logb)
                    end
                end
            end
        end

        for u in starts
            s = _bubble_newton(ctx, u, t)
            if s !== nothing
                return _bubble_result(ctx, s)
            end
        end
    end
    _bubble_failure()
end