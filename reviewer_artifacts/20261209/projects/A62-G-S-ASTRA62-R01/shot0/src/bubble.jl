# Isothermal binary bubble calculation.
#
# The unknowns are log(rho_v) and log(y1/y2). At each trial the vapor
# pressure fixes the liquid density on its high-density branch. This
# enforces pressure equality before the two chemical potentials are
# compared. No critical constants or pure-component vapor pressures
# are required.

@inline function _fractions(u)
    if u >= 0.0
        w = exp(-u)
        return (1.0 / (1.0 + w), w / (1.0 + w))
    else
        w = exp(u)
        return (w / (1.0 + w), 1.0 / (1.0 + w))
    end
end

@inline function _logsum(a, b)
    high = max(a, b)
    return high + log1p(exp(min(a, b) - high))
end

function _bubble_result(T, p, y, rl, rv)
    P = p * R * T
    all(isfinite, (P, y[1], y[2], rl, rv)) &&
        P > 0.0 && rl > rv > 0.0 ||
        error("Invalid coexistence result")
    return (P_Pa=P,
            y_vapor=[y[1], y[2]],
            rho_liquid_mol_m3=rl,
            rho_vapor_mol_m3=rv,
            converged=true)
end

# A binary endpoint has a one-component saturation problem.
# The dimensionless liquid-minus-vapor Gibbs difference decreases
# monotonically with pressure over the shared stable branch range.
function _saturation_difference(c, liquid, vapor, p)
    rl = _density(c, liquid, p)
    rv = _density(c, vapor, p)
    (rl === nothing || rv === nothing || rv <= 0.0) &&
        error("Saturation pressure is outside the common density range")
    al = _alpha(c, rl * c.vol)
    av = _alpha(c, rv * c.vol)
    return (al - av + p * (inv(rl) - inv(rv)) + log(rl / rv), rl, rv)
end

function _endpoint_bubble(T, x, c, branches)
    length(branches) >= 2 ||
        error("No distinct vapor and liquid branches at this temperature")
    vapor = first(branches)
    liquid = last(branches)
    low = max(0.0, liquid.pmin, vapor.pmin)
    high = min(liquid.pmax, vapor.pmax)
    high > low || error("No overlapping vapor and liquid pressure interval")

    fh, rlh, rvh = _saturation_difference(c, liquid, vapor, high)
    if abs(fh) < 1.0e-12
        return _bubble_result(T, high, x, rlh, rvh)
    end
    fh < 0.0 || error("No saturation crossing in the physical pressure range")

    if low == 0.0
        low = high
        bracketed = false
        for iteration in 1:150
            low *= 0.01
            low > 0.0 || break
            fl, _, _ = _saturation_difference(c, liquid, vapor, low)
            if fl >= 0.0
                bracketed = true
                break
            end
        end
        bracketed || error("Could not bracket the saturation pressure")
    else
        fl, rll, rvl = _saturation_difference(c, liquid, vapor, low)
        if abs(fl) < 1.0e-12
            return _bubble_result(T, low, x, rll, rvl)
        end
        fl > 0.0 || error("No saturation crossing between spinodals")
    end

    loglow, loghigh = log(low), log(high)
    for iteration in 1:110
        mid = 0.5 * (loglow + loghigh)
        p = clamp(exp(mid), low, high)
        value, rl, rv = _saturation_difference(c, liquid, vapor, p)
        if abs(value) < 2.0e-12
            return _bubble_result(T, p, x, rl, rv)
        elseif value > 0.0
            loglow = mid
        else
            loghigh = mid
        end
    end
    error("Pure-component saturation calculation did not converge")
end

# Chemical potential residuals expressed on a common density reference.
# This form avoids taking log(Z_l) at very small saturation pressure.
function _bubble_trial(ctx, h, u)
    isfinite(h) && isfinite(u) && -700.0 < h < 700.0 || return nothing
    y = _fractions(u)
    min(y[1], y[2]) > 0.0 || return nothing
    rv = exp(h)
    cv = _composition_model(ctx.fluid, ctx.T, y)
    etav = rv * cv.vol.v
    0.0 < etav < ETA_MAX || return nothing
    v = _response(cv, rv)
    v.Z > 0.0 && v.D > 0.0 || return nothing
    p = rv * v.Z
    isfinite(p) && p > 0.0 || return nothing

    rl = _density(ctx.c, ctx.liquid, p)
    rl === nothing && return nothing
    rl > rv || return nothing
    ratio = rv / rl
    gap = 1.0 - ratio
    gap > 1.0e-6 || return nothing
    l = _response(ctx.cl, rl)
    l.D > 0.0 || return nothing

    x = ctx.x
    common = h - log(rl) + v.a - l.a + v.Z - l.Z
    f1 = common + log(y[1]) - log(x[1]) + y[2] * v.q - x[2] * l.q
    f2 = common + log(y[2]) - log(x[2]) - y[1] * v.q + x[1] * l.q

    # Deflation suppresses the continuum of identical-phase solutions.
    merit = max(abs(f1), abs(f2)) / (gap * gap)
    isfinite(merit) || return nothing
    return (h=h, u=u, y=y, rv=rv, rl=rl, p=p, v=v, l=l,
            f1=f1, f2=f2, ratio=ratio, gap=gap, merit=merit,
            etav=etav)
end

# Derivatives of the chemical potentials after elimination of rho_l.
# The pressure response of the liquid is its partial molar volume.
function _bubble_step(ctx, trial, deflate)
    x, y = ctx.x, trial.y
    v, l = trial.v, trial.l
    r = trial.ratio
    yy = y[1] * y[2]
    a1 = 1.0 - r * (1.0 + x[2] * l.U / l.D)
    a2 = 1.0 - r * (1.0 - x[1] * l.U / l.D)
    curvature = 1.0 + yy * v.B
    j11 = a1 * v.D + y[2] * v.U
    j21 = a2 * v.D - y[1] * v.U
    j12 = a1 * yy * v.U + y[2] * curvature
    j22 = a2 * yy * v.U - y[1] * curvature

    if deflate
        dhfactor = 2.0 * r * (1.0 - r * v.D / l.D) / trial.gap
        dufactor = -2.0 * r * r * yy * v.U / (l.D * trial.gap)
        j11 += trial.f1 * dhfactor
        j21 += trial.f2 * dhfactor
        j12 += trial.f1 * dufactor
        j22 += trial.f2 * dufactor
    end

    determinant = j11 * j22 - j12 * j21
    magnitude = max(abs(j11 * j22), abs(j12 * j21), 1.0e-300)
    isfinite(determinant) &&
        abs(determinant) > 1.0e-14 * magnitude || return nothing
    dh = (j12 * trial.f2 - j22 * trial.f1) / determinant
    du = (j21 * trial.f1 - j11 * trial.f2) / determinant
    isfinite(dh) && isfinite(du) || return nothing
    scale = max(1.0, abs(dh) / 3.0, abs(du) / 6.0)
    return (dh / scale, du / scale)
end

@inline function _composition_stable(response, x)
    product = x[1] * x[2]
    return response.D * (1.0 + product * response.B) -
           product * response.U * response.U > 0.0
end

function _accept_bubble(ctx, trial)
    trial.gap > 1.0e-4 || return false
    _composition_stable(trial.v, trial.y) || return false
    _composition_stable(trial.l, ctx.x) || return false
    cy = _prepare(ctx.fluid, ctx.T, trial.y)
    vapor = first(_branches(cy))
    trial.etav <= vapor.hi * (1.0 + 1.0e-10) || return false
    # Check the EOS independently of the chemical potential merit.
    pl = trial.rl * trial.l.Z
    return abs(pl - trial.p) <=
           2.0e-9 * trial.p + 2.0e-11 * trial.rl
end

function _bubble_newton(ctx, h, u)
    trial = _bubble_trial(ctx, h, u)
    trial === nothing && return nothing
    for iteration in 1:65
        if trial.merit < 2.0e-10
            if _accept_bubble(ctx, trial)
                return _bubble_result(ctx.T, trial.p, trial.y,
                                      trial.rl, trial.rv)
            end
            return nothing
        end

        advanced = false
        # The ordinary Newton direction is effective for well-separated
        # phases. The deflated direction improves behavior near collapse.
        for deflate in (false, true)
            step = _bubble_step(ctx, trial, deflate)
            step === nothing && continue
            dh, du = step
            fraction = 1.0
            for backtrack in 1:20
                candidate = _bubble_trial(ctx, trial.h + fraction * dh,
                                          trial.u + fraction * du)
                if candidate !== nothing &&
                   candidate.merit < trial.merit * (1.0 - 1.0e-4 * fraction)
                    trial = candidate
                    advanced = true
                    break
                end
                fraction *= 0.5
            end
            advanced && break
        end
        advanced || return nothing
    end
    return nothing
end

# At low vapor density, exp(mu_l/RT) on the density reference estimates
# the vapor partial densities. Use a dense reference if the liquid
# isotherm has no zero-pressure intercept.
function _ideal_seed(ctx)
    b = ctx.liquid
    rl = b.lo > 0.0 && b.pmin <= 0.0 ? _density(ctx.c, b, 0.0) : nothing
    if rl === nothing || rl <= 0.0
        eta = clamp(0.28, b.lo + 0.05 * (b.hi - b.lo),
                    b.hi - 0.05 * (b.hi - b.lo))
        rl = eta / ctx.c.vol
    end
    l = _response(ctx.cl, rl)
    x = ctx.x
    common = log(rl) + l.a + l.Z - 1.0
    log1 = common + log(x[1]) + x[2] * l.q
    log2 = common + log(x[2]) - x[1] * l.q
    u = log1 - log2
    h = _logsum(log1, log2)
    y = _fractions(u)
    cy = _prepare(ctx.fluid, ctx.T, y)
    firstbranch = first(_branches(cy))
    cap = min(0.09, 0.85 * firstbranch.hi)
    return min(h, log(cap / cy.vol)), u
end

# Additional starting points cover finite-pressure liquid branches,
# strongly asymmetric mixtures and neighborhoods of critical points.
# Retain the best pressure-matched trial for each vapor composition.
function _bubble_seeds(ctx, initial_u)
    base = log(ctx.x[1]) - log(ctx.x[2])
    candidates = Float64[initial_u, base]
    for offset in (0.025, 0.10, 0.30, 0.65, 1.2, 2.0, 3.5, 6.0, 10.0, 16.0)
        push!(candidates, base + offset, base - offset)
    end
    seeds = Tuple{Float64,Float64,Float64}[]
    for u in candidates
        isfinite(u) || continue
        y = _fractions(u)
        min(y[1], y[2]) > 0.0 || continue
        cy = _prepare(ctx.fluid, ctx.T, y)
        vapor = first(_branches(cy))
        low = max(ctx.liquid.pmin, 0.0)
        high = min(vapor.pmax, ctx.liquid.pmax)
        high > low || continue
        lowrho = _density(cy, vapor, low)
        highrho = _density(cy, vapor, high)
        (lowrho === nothing || highrho === nothing) && continue
        etalo = lowrho * cy.vol
        etahi = highrho * cy.vol
        bestscore = Inf
        besth = 0.0
        for fraction in (0.000001, 0.00005, 0.0005, 0.002, 0.008,
                         0.02, 0.05, 0.10, 0.16, 0.23, 0.32, 0.43,
                         0.55, 0.68, 0.80, 0.90, 0.97, 0.995)
            eta = etalo + fraction * (etahi - etalo)
            eta > 0.0 || continue
            h = log(eta / cy.vol)
            trial = _bubble_trial(ctx, h, u)
            if trial !== nothing && trial.merit < bestscore
                bestscore = trial.merit
                besth = h
            end
        end
        isfinite(bestscore) && push!(seeds, (bestscore, besth, u))
    end
    sort!(seeds; by=first)
    return seeds
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find binary vapor-liquid coexistence at fixed temperature and liquid
composition. Return pressure in Pa, vapor mole fractions and molar
densities in mol/m^3. Pure composition endpoints use a saturation solve.

A calculation that cannot establish distinct coexisting phases raises
an error.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    fluid, x = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(DimensionMismatch("bubble_point requires two components"))
    _positive_vector(molar_mass_g_mol, 2, "molar masses")
    c = _prepare(fluid, T, x)
    branches = _branches(c)
    if x[1] == 0.0 || x[2] == 0.0
        return _endpoint_bubble(T, x, c, branches)
    end

    ctx = (fluid=fluid, T=T, x=x, c=c,
           cl=_composition_model(fluid, T, x),
           liquid=last(branches))
    h, u = _ideal_seed(ctx)
    result = _bubble_newton(ctx, h, u)
    result !== nothing && return result

    for (_, hseed, useed) in _bubble_seeds(ctx, u)
        result = _bubble_newton(ctx, hseed, useed)
        result !== nothing && return result
    end

    error("No distinct, locally stable binary bubble point converged at the specified temperature and composition")
end