# Binary equilibrium is solved using log vapor density and the change
# in composition log odds. Pressure equality determines the liquid
# density on its high-density increasing branch at every trial.
#
# At equal T and P the component equilibrium residual is
# log(rhoL/rhoV) + log(x_i/y_i) + muL_i/(RT) - muV_i/(RT).
# This formulation remains well scaled at low vapor pressure.

@inline function _logaddexp(a, b)
    z = max(a, b)
    return z + log1p(exp(min(a, b) - z))
end

function _vapor_composition(x, shift)
    if iszero(x[1]) || iszero(x[2])
        return copy(x)
    end
    odds = log(x[1]) - log(x[2]) + shift
    t = exp(-abs(odds))
    denominator = 1.0 + t
    if odds >= 0.0
        return [1.0 / denominator, t / denominator]
    else
        return [t / denominator, 1.0 / denominator]
    end
end

function _bubble_trial(ctx, logrho, shift)
    if !(isfinite(logrho) && isfinite(shift) &&
         -700.0 < logrho < 700.0 && abs(shift) < 700.0)
        return nothing
    end

    x = ctx.x
    y = _vapor_composition(x, shift)
    if !ctx.pure && (iszero(y[1]) || iszero(y[2]))
        return nothing
    end

    rv = exp(logrho)
    qv = _isotherm(ctx.fluid, ctx.T, y)
    ev = rv * qv.scale
    0.0 < ev < ETA_MAX || return nothing

    zv = _zfactor(qv, ev)
    isfinite(zv) && zv > 0.0 || return nothing
    _slope(qv, ev) > 0.0 || return nothing

    # p_r is pressure divided by RT, in mol/m3.
    p_r = rv * zv
    el = _invert_branch(ctx.ql, ctx.branch, p_r * ctx.ql.scale)
    el === nothing && return nothing
    rl = el / ctx.ql.scale
    rl > rv * (1.0 + 1.0e-7) || return nothing

    zl = p_r / rl
    mul = _chemical_potentials(ctx.fluid, ctx.T, x, ctx.ql, el, zl)
    muv = _chemical_potentials(ctx.fluid, ctx.T, y, qv, ev, zv)
    d1 = mul[1] - muv[1]
    d2 = mul[2] - muv[2]
    logr = log(rl) - logrho

    if ctx.pure
        f = logr + (x[1] > 0.0 ? d1 : d2)
        g = shift
    else
        # The weighted mean and difference vanish exactly when both
        # component fugacity equalities hold.
        r1 = logr + log(x[1]) - log(y[1]) + d1
        r2 = logr + log(x[2]) - log(y[2]) + d2
        f = y[1] * r1 + y[2] * r2
        g = d1 - d2 - shift
    end

    all(isfinite, (f, g, p_r, rl, rv)) || return nothing
    return (; f, g, p_r, rl, rv, y, el, ev, qv)
end

@inline _bubble_error(w) = max(abs(w.f), abs(w.g))

# Centered differences in dimensionless coordinates. Use a one-sided
# derivative if the other perturbation crosses a branch boundary.
function _bubble_column(ctx, s, v, w, column)
    h = 1.0e-5
    for attempt in 1:5
        ds = column == 1 ? h : 0.0
        dv = column == 2 ? h : 0.0
        plus = _bubble_trial(ctx, s + ds, v + dv)
        minus = _bubble_trial(ctx, s - ds, v - dv)
        if plus !== nothing && minus !== nothing
            return ((plus.f - minus.f) / (2.0 * h),
                    (plus.g - minus.g) / (2.0 * h))
        elseif plus !== nothing
            return ((plus.f - w.f) / h, (plus.g - w.g) / h)
        elseif minus !== nothing
            return ((w.f - minus.f) / h, (w.g - minus.g) / h)
        end
        h *= 0.1
    end
    return nothing
end

function _bubble_newton(ctx, s, v)
    w = _bubble_trial(ctx, s, v)
    w === nothing && return nothing

    for iteration in 1:70
        err = _bubble_error(w)
        gap = 1.0 - w.rv / w.rl
        if err <= 2.0e-10 * min(1.0, 10.0 * gap)
            # Exclude the trivial same-phase solution.
            gap > 1.0e-5 || return nothing
            return w
        end

        col1 = _bubble_column(ctx, s, v, w, 1)
        col1 === nothing && return nothing
        a, c = col1

        if ctx.pure
            abs(a) > 1.0e-13 || return nothing
            ds = -w.f / a
            dv = 0.0
        else
            col2 = _bubble_column(ctx, s, v, w, 2)
            col2 === nothing && return nothing
            b, d = col2
            det = a * d - b * c
            if !isfinite(det) ||
               abs(det) <= 1.0e-13 * max(1.0, abs(a * d), abs(b * c))
                return nothing
            end
            ds = (b * w.g - d * w.f) / det
            dv = (c * w.f - a * w.g) / det
        end

        isfinite(ds) && isfinite(dv) || return nothing
        damping = min(1.0, 2.0 / max(abs(ds), 1.0e-30),
                      4.0 / max(abs(dv), 1.0e-30))
        accepted = false

        for backtrack in 1:30
            sn = s + damping * ds
            vn = v + damping * dv
            next = _bubble_trial(ctx, sn, vn)
            if next !== nothing && _bubble_error(next) < err
                s, v, w = sn, vn, next
                accepted = true
                break
            end
            damping *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

# A converged candidate must be on the low-density vapor branch.
# Rechecking both pressure equations also detects numerical loss of
# resolution at exceptionally low liquid pressures.
function _valid_bubble(ctx, w)
    w === nothing && return false
    _bubble_error(w) <= 1.0e-8 || return false
    w.rl > w.rv * (1.0 + 1.0e-5) || return false
    w.p_r > 0.0 || return false

    vapor_branch = first(_branches(w.qv))
    w.ev <= vapor_branch[2] * (1.0 + 1.0e-9) || return false
    _slope(ctx.ql, w.el) > 0.0 || return false
    _slope(w.qv, w.ev) > 0.0 || return false

    p_liquid = w.rl * _zfactor(ctx.ql, w.el)
    p_vapor = w.rv * _zfactor(w.qv, w.ev)
    tol = 2.0e-8 * w.p_r + 1.0e-12 * w.rl * max(1.0, ctx.ql.m0)
    return abs(p_liquid - w.p_r) <= tol &&
           abs(p_vapor - w.p_r) <= tol
end

# Establish a vapor-density interval compatible with the minimum
# pressure on the liquid branch and the vapor spinodal.
function _seed_interval(ctx, shift, liquid_reference)
    y = _vapor_composition(ctx.x, shift)
    qv = _real_isotherm(ctx.fluid, ctx.T, y)
    vb = first(_branches(qv))
    vhigh = vb[2] / qv.scale
    vhigh = min(vhigh, 0.995 * liquid_reference)
    vlow = 0.0

    if ctx.pmin > 0.0
        e = _invert_branch(qv, vb, ctx.pmin * qv.scale)
        e === nothing && return nothing
        vlow = e / qv.scale
    end
    if !(isfinite(vhigh) && vhigh > vlow * (1.0 + 1.0e-10))
        return nothing
    end
    return vlow, vhigh
end

function _bubble_result(T, w)
    return (P_Pa = R * T * w.p_r,
            y_vapor = w.y ./ sum(w.y),
            rho_liquid_mol_m3 = w.rl,
            rho_vapor_mol_m3 = w.rv,
            converged = true)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Calculate the isothermal binary bubble pressure, vapor composition and
coexisting molar densities. Binary endpoints are treated as pure-fluid
saturation calculations. A distinct liquid and vapor are required.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, fluid = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _positive_vector(molar_mass_g_mol, 2, "molar_mass_g_mol")

    ql = _real_isotherm(fluid, T, x)
    branches = _branches(ql)
    branch = last(branches)
    pure = iszero(x[1]) || iszero(x[2])
    if pure && length(branches) < 2
        throw(ErrorException("no distinct pure-fluid saturation branches"))
    end

    pmin = max(0.0, _reduced_pressure(ql, branch[1]) / ql.scale)
    ctx = (; T, x, fluid, ql, branch, pure, pmin)

    # The low-pressure liquid gives a first estimate from ideal vapor
    # chemical potentials. Near the critical region the liquid minimum
    # pressure can be positive, so start just inside that branch.
    if branch[1] > 0.0
        if pmin == 0.0
            e0 = _invert_branch(ql, branch, 0.0)
            e0 === nothing &&
                throw(ErrorException("could not initialize the liquid branch"))
        else
            e0 = branch[1] + 0.002 * (branch[2] - branch[1])
        end
    else
        # Some asymmetric mixtures have no loop at liquid composition
        # even though a different vapor composition can coexist.
        e0 = min(0.30, 0.65 * branch[2])
    end

    rl0 = e0 / ql.scale
    z0 = _zfactor(ql, e0)
    mu0 = _chemical_potentials(fluid, T, x, ql, e0, z0)
    if pure
        shift0 = 0.0
        logideal = log(rl0) + (x[1] > 0.0 ? mu0[1] : mu0[2])
    else
        shift0 = clamp(mu0[1] - mu0[2], -100.0, 100.0)
        logideal = log(rl0) +
                   _logaddexp(log(x[1]) + mu0[1], log(x[2]) + mu0[2])
    end
    ideal = exp(clamp(logideal, -650.0, 650.0))

    # Multiple initial compositions and densities provide recovery for
    # strongly asymmetric systems without compound-specific guesses.
    shifts = pure ? [0.0] :
             unique([shift0, 0.5 * shift0, 0.0, 2.0, -2.0,
                     5.0, -5.0, 10.0, -10.0, 20.0, -20.0])

    for shift in shifts
        bounds = _seed_interval(ctx, shift, rl0)
        bounds === nothing && continue
        lower, upper = bounds
        width = upper - lower

        lowstart = lower > 0.0 ? lower + 0.025 * width :
                   max(1.0e-280, min(ideal, 1.0e-8 * upper))
        highstart = lower + 0.94 * width
        lowstart < highstart || continue
        estimate = clamp(ideal, lowstart, highstart)

        seeds = unique([estimate,
                        lower + 0.45 * width,
                        lower + 0.80 * width,
                        lower + 0.12 * width,
                        lower + 0.97 * width])
        for rv0 in seeds
            rv0 > 0.0 || continue
            w = _bubble_newton(ctx, log(rv0), shift)
            if _valid_bubble(ctx, w)
                return _bubble_result(T, w)
            end
        end
    end

    throw(ErrorException("binary bubble solver did not find distinct coexisting phases"))
end