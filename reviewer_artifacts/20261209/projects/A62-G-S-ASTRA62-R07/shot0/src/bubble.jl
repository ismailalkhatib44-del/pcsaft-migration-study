# Isothermal binary bubble calculation. The independent unknowns are
# log(vapor molar density) and log(y1/y2). Liquid density is eliminated
# by solving the pressure equation on the highest-density branch.

function _bubble_failure()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

function _logistic_pair(t)
    if t >= 0.0
        a = exp(-t)
        return (1.0 / (1.0 + a), a / (1.0 + a))
    else
        a = exp(t)
        return (a / (1.0 + a), 1.0 / (1.0 + a))
    end
end

function _logsumexp(a, b)
    h = max(a, b)
    return h + log1p(exp(min(a, b) - h))
end

function _bubble_context(T, x, p)
    cl = _prepare(T, x, p)
    branches = _branches(cl)
    bl = last(branches)
    binary = x[1] > 0.0 && x[2] > 0.0
    cxl = binary ? _composition_model(T, x, p) : nothing
    tx = binary ? log(x[1]) - log(x[2]) : 0.0
    pmin = max(0.0, _reduced_pressure(cl, bl[1]) / cl.volume)
    return (T=T, x=x, p=p, cl=cl, cxl=cxl, bl=bl, binary=binary,
            tx=tx, pmin=pmin, nbranches=length(branches))
end

# The pressure scale here is P/(RT), in mol/m^3.
function _bubble_trial(ctx, v, t)
    isfinite(v) && isfinite(t) && abs(t) <= 700.0 || return nothing
    rv = exp(v)
    isfinite(rv) && rv > 0.0 || return nothing
    y = ctx.binary ? _logistic_pair(t) : ctx.x
    cv = _prepare(ctx.T, y, ctx.p)
    ev = rv * cv.volume
    0.0 < ev < MAX_ETA || return nothing
    mv = _mechanical(cv, ev)
    mv.Z > 0.0 && mv.D > 0.0 || return nothing

    pr = rv * mv.Z
    isfinite(pr) && pr > ctx.pmin || return nothing
    el = _density_root(ctx.cl, ctx.bl, pr * ctx.cl.volume)
    isfinite(el) && el > 0.0 || return nothing
    ml = _mechanical(ctx.cl, el)
    ml.D > 0.0 || return nothing
    rl = el / ctx.cl.volume
    ratio = rl / rv
    isfinite(ratio) && ratio > 1.0000001 || return nothing

    # Use the common pressure in both chemical potentials. This also
    # avoids taking a logarithm of a nearly cancelled liquid Z.
    zl = pr / rl
    common = log(ratio) + ml.a - mv.a + zl - mv.Z
    if ctx.binary
        dl = _composition_derivatives(ctx.cxl, rl, ml)
        cxv = _composition_model(ctx.T, y, ctx.p)
        dv = _composition_derivatives(cxv, rv, mv)
        delta = y[1] - ctx.x[1]

        # Mean and difference of log fugacity residuals. The mean
        # uses vapor mole fractions as weights.
        mean_res = common + delta * dl.ax +
                   y[1] * (log(ctx.x[1]) - log(y[1])) +
                   y[2] * (log(ctx.x[2]) - log(y[2]))
        diff_res = ctx.tx - t + dl.ax - dv.ax
        zxl = dl.zx
        zxv = dv.zx
        avxx = dv.axx
        alxx = dl.axx
        weight = y[1] * y[2]
    else
        delta = 0.0
        mean_res = common
        diff_res = 0.0
        zxl = 0.0
        zxv = 0.0
        avxx = 0.0
        alxx = 0.0
        weight = 0.0
    end

    err = max(abs(mean_res), abs(diff_res))
    all(isfinite, (err, zxl, zxv, avxx, alxx)) || return nothing
    return (
        v=v, t=t, y=y, rv=rv, rl=rl, ratio=ratio, ev=ev, el=el,
        pr=pr, cv=cv, ml=ml, mv=mv, delta=delta,
        mean_res=mean_res, diff_res=diff_res, err=err,
        zxl=zxl, zxv=zxv, avxx=avxx, alxx=alxx, weight=weight
    )
end

# Newton direction obtained by differentiating equal pressures and
# equal component chemical potentials. The Gibbs-Duhem relation removes
# the vapor composition derivative from the first elimination step.
function _bubble_direction(s)
    denom = (s.ratio - 1.0) * s.ml.D - s.delta * s.zxl
    isfinite(denom) && abs(denom) > 1.0e-15 || return nothing
    du = s.mean_res / denom
    rhs1 = s.ratio * s.ml.D * du
    rhs2 = s.diff_res + s.zxl * du

    a = s.mv.D
    b = s.weight * s.zxv
    c = s.zxv
    d = 1.0 + s.weight * s.avxx
    det = a * d - b * c
    isfinite(det) && abs(det) > 1.0e-15 || return nothing
    dv = (rhs1 * d - b * rhs2) / det
    dt = (a * rhs2 - c * rhs1) / det
    all(isfinite, (du, dv, dt)) || return nothing
    return (du=du, dv=dv, dt=dt)
end

function _bubble_certify(ctx, s)
    s.err <= 2.0e-9 || return nothing
    s.ratio > 1.00001 || return nothing
    s.ml.D > 0.0 && s.mv.D > 0.0 || return nothing

    # The vapor must be on its low-density branch.
    bv = first(_branches(s.cv))
    s.ev <= bv[2] + 1.0e-12 || return nothing

    if ctx.binary
        vapdet = s.mv.D * (1.0 + s.weight * s.avxx) -
                 s.weight * _sq(s.zxv)
        wx = ctx.x[1] * ctx.x[2]
        liqdet = s.ml.D * (1.0 + wx * s.alxx) - wx * _sq(s.zxl)
        vapdet > 0.0 && liqdet > 0.0 || return nothing
    end

    target = s.pr * ctx.cl.volume
    mismatch = abs(s.el * s.ml.Z - target)
    rounding = 256.0 * eps(Float64) * s.el *
               max(1.0, abs(s.ml.a), abs(s.ml.D))
    mismatch <= max(1.0e-8 * target, rounding) || return nothing

    pressure = R * ctx.T * s.pr
    isfinite(pressure) && pressure > 0.0 || return nothing
    sy = s.y[1] + s.y[2]
    return (
        P_Pa=pressure,
        y_vapor=[s.y[1] / sy, s.y[2] / sy],
        rho_liquid_mol_m3=s.rl,
        rho_vapor_mol_m3=s.rv,
        converged=true
    )
end

function _bubble_newton(ctx, v, t)
    s = _bubble_trial(ctx, v, t)
    s === nothing && return nothing
    for iteration in 1:65
        direction = _bubble_direction(s)
        direction === nothing && return nothing
        size_step = max(abs(direction.dv), abs(direction.dt), abs(direction.du))
        if s.err < 2.0e-10 && size_step < 2.0e-7
            return _bubble_certify(ctx, s)
        end

        factor = min(1.0, 2.0 / max(abs(direction.dv), 1.0e-30),
                     4.0 / max(abs(direction.dt), 1.0e-30))
        accepted = false
        for backtrack in 1:24
            vn = s.v + factor * direction.dv
            tn = ctx.binary ? s.t + factor * direction.dt : 0.0
            candidate = _bubble_trial(ctx, vn, tn)
            if candidate !== nothing &&
               candidate.err < s.err * (1.0 - 1.0e-4 * factor)
                s = candidate
                accepted = true
                break
            end
            factor *= 0.5
        end
        if !accepted
            if s.err < 2.0e-9 && size_step < 1.0e-6
                return _bubble_certify(ctx, s)
            end
            return nothing
        end
    end
    return nothing
end

# A low-pressure liquid gives an initial estimate of the equilibrium
# partial vapor densities from its residual chemical potentials.
function _bubble_estimate(ctx, el)
    ml = _mechanical(ctx.cl, el)
    rl = el / ctx.cl.volume
    common = log(rl) + ml.a + ml.Z - 1.0
    if ctx.binary
        ax = _composition_energy(ctx.cxl, rl).first
        a = log(ctx.x[1]) + ctx.x[2] * ax
        b = log(ctx.x[2]) - ctx.x[1] * ax
        return (t=clamp(a - b, -690.0, 690.0),
                v=common + _logsumexp(a, b))
    else
        return (t=0.0, v=common)
    end
end

function _bubble_seeds(ctx, t, ideal_v, anchor)
    y = ctx.binary ? _logistic_pair(t) : ctx.x
    cv = _prepare(ctx.T, y, ctx.p)
    branches = _branches(cv)
    bv = first(branches)
    emin = 0.0
    if ctx.pmin > 0.0
        emin = _density_root(cv, bv, ctx.pmin * cv.volume)
        isfinite(emin) || return Float64[]
    end
    emax = bv[2]
    if length(branches) == 1
        emax = min(emax, max(0.32, emin + 0.1 * (emax - emin)))
    end
    emax > emin || return Float64[]
    span = emax - emin
    upper = emin + 0.975 * span
    lower = emin > 0.0 ? emin + 0.025 * span : 0.0
    seeds = Float64[]

    if isfinite(ideal_v)
        eideal = exp(clamp(ideal_v + log(cv.volume), -690.0, 1.0))
        e = clamp(eideal, lower, upper)
        e > 0.0 && push!(seeds, log(e / cv.volume))
    end

    pa = _reduced_pressure(ctx.cl, anchor) / ctx.cl.volume
    if isfinite(pa) && pa > ctx.pmin
        ea = _density_root(cv, bv, pa * cv.volume)
        if isfinite(ea) && emin < ea < emax
            push!(seeds, log(ea / cv.volume))
        end
    end

    for f in (0.25, 0.65, 0.90, 0.05)
        push!(seeds, log((emin + f * span) / cv.volume))
    end
    return seeds
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Compute an isothermal binary bubble pressure, the normalized vapor
composition, and both molar densities. A pure endpoint may be specified
using a binary composition with one zero mole fraction.

A failed search or absence of a distinct admissible vapor-liquid solution
returns `converged=false` and NaN numerical fields.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    _positive_vector(molar_mass_g_mol, 2, "molar_mass_g_mol")
    ctx = _bubble_context(T, x, p)

    if !ctx.binary && ctx.nbranches == 1
        return _bubble_failure()
    end

    lo, hi = ctx.bl
    if lo > 0.0 && _reduced_pressure(ctx.cl, lo) <= 0.0
        anchor = _density_root(ctx.cl, ctx.bl, 0.0)
        isfinite(anchor) || return _bubble_failure()
    elseif lo > 0.0
        anchor = lo
    else
        anchor = min(0.23, 0.8 * hi)
    end

    estimate = _bubble_estimate(ctx, anchor)
    guesses = Float64[estimate.t]
    if ctx.binary
        TX = ctx.tx
        shift = estimate.t - TX
        append!(guesses, (
            TX + 0.65 * shift,
            TX + 1.35 * shift,
            TX,
            TX + 2.0,
            TX - 2.0,
            TX + 5.0,
            TX - 5.0,
            TX + 9.0,
            TX - 9.0
        ))
    end

    # First try the physically motivated estimate. Additional seeds
    # allow for asymmetric systems and near-critical branch restrictions.
    used = Float64[]
    for guess in guesses
        isfinite(guess) || continue
        t = clamp(guess, -690.0, 690.0)
        any(a -> abs(a - t) < 1.0e-9, used) && continue
        push!(used, t)
        seeds = _bubble_seeds(ctx, t, estimate.v, anchor)
        for v in seeds
            result = _bubble_newton(ctx, v, t)
            result === nothing || return result
        end
    end
    return _bubble_failure()
end