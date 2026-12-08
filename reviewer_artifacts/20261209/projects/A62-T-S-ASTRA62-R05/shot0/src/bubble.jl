# Binary isothermal phase equilibrium.
#
# Unknowns are log(cL), log(cV), and t = log(K1/K2).
# Normalization is imposed analytically by
# y_i = x_i exp(t_i) / sum_j x_j exp(t_j), with t_1=t and t_2=0.
#
# The chemical potential equations use log(c_i) + mu_res_i/(RT).
# They do not require log(ZL) during an iteration. This permits a
# zero-pressure liquid root to provide a useful starting point.

@inline function _vapor_composition(x, t)
    if x[1] == 0.0 || x[2] == 0.0
        return x, 0.0
    end
    a = log(x[1]) + t
    b = log(x[2])
    shift = max(a, b)
    w1 = exp(a - shift)
    w2 = exp(b - shift)
    w = w1 + w2
    y = (w1 / w, w2 / w)
    # sum_i y_i log(y_i/x_i)
    kl = y[1] * t - (shift + log(w))
    return y, kl
end

@inline _mechanical(a) = 1.0 + 2.0 * a.r + a.rr

@inline function _stability(a, x)
    xy = x[1] * x[2]
    return _mechanical(a) * (1.0 + xy * a.xx) - xy * a.rx * a.rx
end

# Project the two chemical-potential residuals onto their vapor-weighted
# mean and their difference. These projections stay well conditioned at
# dilute compositions.
function _bubble_residual(T, x, model, liquid, cL, cV, t)
    if !(isfinite(cL) && isfinite(cV) && isfinite(t) &&
         cL > cV > 0.0 && cV / cL < 1.0 - 1.0e-6)
        return nothing
    end

    etaL = cL * liquid.D.v
    0.0 < etaL < MAX_ETA || return nothing

    y, kl = _vapor_composition(x, t)
    vapor = _isotherm(T, _active_composition(y), model)
    etaV = cV * vapor.D.v
    0.0 < etaV < MAX_ETA || return nothing

    al = _energy(liquid, _radial(cL) * liquid.D)
    av = _energy(vapor, _radial(cV) * vapor.D)
    sl = _mechanical(al)
    sv = _mechanical(av)
    zv = 1.0 + av.r
    zl = 1.0 + al.r
    detv = _stability(av, y)

    if !(sl > 0.0 && sv > 0.0 && zv > 0.0 && detv > 0.0)
        return nothing
    end

    ratio = cV / cL
    fp = zl - ratio * zv
    fq = log(ratio) + kl + av.v + av.r - al.v - al.r -
         (y[1] - x[1]) * al.x
    fd = t + av.x - al.x

    # Deflate the coincident-phase solution.
    gap = 1.0 - ratio
    merit = max(abs(fp), abs(fq), abs(fd)) / gap
    isfinite(merit) || return nothing

    return (al=al, av=av, sl=sl, sv=sv, zv=zv, zl=zl, detv=detv,
            y=y, ratio=ratio, fp=fp, fq=fq, fd=fd, merit=merit,
            etaL=etaL, etaV=etaV)
end

# Newton correction obtained from the exact Helmholtz Hessians.
# The pressure row is scaled by the current liquid molar density.
# A vapor-weighted sum eliminates the composition derivative from
# the first elimination step by the Gibbs-Duhem identity.
function _bubble_step(b, x)
    y = b.y
    xy = y[1] * y[2]
    zxl = b.al.rx
    zxv = b.av.rx
    averageL = b.sl + (y[1] - x[1]) * zxl
    denominator = b.sl - b.ratio * averageL

    abs(denominator) > 1.0e-15 || return nothing

    dl = (-b.fp - b.ratio * b.fq) / denominator
    rhs1 = averageL * dl - b.fq
    rhs2 = zxl * dl - b.fd

    composition_factor = 1.0 + xy * b.av.xx
    dv = (composition_factor * rhs1 - xy * zxv * rhs2) / b.detv
    dt = (b.sv * rhs2 - zxv * rhs1) / b.detv

    all(isfinite, (dl, dv, dt)) || return nothing
    return (dl, dv, dt)
end

function _acceptable_bubble(T, x, model, b, cL, cV, liquid_lo)
    gap = 1.0 - b.ratio
    gap > 1.0e-5 || return false
    b.etaL >= liquid_lo - 1.0e-10 || return false
    b.zl > 0.0 || return false
    _stability(b.al, x) > 0.0 || return false
    b.detv > 0.0 || return false

    # Verify that a vapor root really belongs to the dilute branch.
    vs = _isotherm(T, b.y, model)
    vbranch = first(_branches(vs))
    b.etaV <= vbranch[2] + 1.0e-9 || return false

    # Equality of the component chemical potentials is equivalent to
    # equality of fugacities at the common pressure.
    q1 = b.fq + b.y[2] * b.fd
    q2 = b.fq - b.y[1] * b.fd
    max(abs(q1), abs(q2)) <= 5.0e-9 || return false

    pv = cV * b.zv
    pl = cL * b.zl
    abs(pv - pl) <= 2.0e-9 * pv + 1.0e-13 * cL || return false
    return true
end

function _bubble_newton(T, x, model, liquid, liquid_lo, cL0, cV0, t0)
    cL, cV, t = cL0, cV0, t0
    b = _bubble_residual(T, x, model, liquid, cL, cV, t)
    b === nothing && return nothing

    for iteration in 1:90
        gap = 1.0 - b.ratio
        chem_tol = max(5.0e-14, 2.0e-11 * gap * gap)
        p_tol = 4.0e-14 + 2.0e-12 * b.ratio * b.zv

        if abs(b.fp) <= p_tol && max(abs(b.fq), abs(b.fd)) <= chem_tol
            if _acceptable_bubble(T, x, model, b, cL, cV, liquid_lo)
                P = R * T * cV * b.zv
                isfinite(P) && P > 0.0 || return nothing
                return (P_Pa=P, y_vapor=Float64[b.y[1], b.y[2]],
                        rho_liquid_mol_m3=cL, rho_vapor_mol_m3=cV,
                        converged=true)
            end
            return nothing
        end

        correction = _bubble_step(b, x)
        correction === nothing && return nothing
        dl, dv, dt = correction

        scale = max(1.0, abs(dl) / 0.25, abs(dv) / 1.5, abs(dt) / 3.0)
        step = 1.0 / scale
        accepted = false

        for backtrack in 1:26
            trialL = cL * exp(step * dl)
            trialV = cV * exp(step * dv)
            trialt = t + step * dt

            if trialL * liquid.D.v > liquid_lo
                trial = _bubble_residual(T, x, model, liquid, trialL, trialV, trialt)
                if trial !== nothing &&
                   trial.merit < b.merit * (1.0 - 1.0e-5 * step)
                    cL, cV, t = trialL, trialV, trialt
                    b = trial
                    accepted = true
                    break
                end
            end
            step *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

# Generate liquid starting points solely from the input isotherm.
function _liquid_seeds(s, intervals)
    seeds = Float64[]
    lo, hi = last(intervals)
    if length(intervals) > 1
        pmin = _scaled_pressure(s, lo)
        pmax = _scaled_pressure(s, first(intervals)[2])
        if pmin <= 0.0 && _scaled_pressure(s, hi) > 0.0
            push!(seeds, _root(s, lo, hi, 0.0))
        end
        if pmax > max(0.0, pmin)
            lower = max(0.0, pmin)
            upper = min(pmax, _scaled_pressure(s, hi))
            if upper > lower
                for w in (0.5, 0.15, 0.85)
                    p = lower + w * (upper - lower)
                    push!(seeds, _root(s, lo, hi, p))
                end
            end
        end
        push!(seeds, lo + 0.025 * (hi - lo))
        push!(seeds, lo + 0.10 * (hi - lo))
    end

    # A binary mixture can have a bubble point even when its fixed-x
    # pressure isotherm has no van der Waals loop.
    for e in (0.32, 0.25, 0.20, 0.16, 0.12, 0.085, 0.40, 0.48)
        if lo < e < hi && _slope(s, e) > 0.0
            push!(seeds, e)
        end
    end
    return seeds
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute a binary bubble pressure at fixed temperature and normalized
liquid composition. Returns the pressure in Pa, the vapor mole fractions,
and the two molar densities in mol/m³.

A distinct vapor phase, mechanical stability, and equality of component
fugacities are required. A failure to find such a solution raises an
error. Binary endpoint compositions give the corresponding pure-fluid
saturation calculation when a coexistence solution exists.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, model = _model(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(DimensionMismatch("bubble_point requires exactly two components"))
    _masses(molar_mass_g_mol, 2)

    s = _isotherm(T, x, model)
    intervals = _branches(s)
    liquid_lo = last(intervals)[1]
    liquid = _isotherm(T, _active_composition(x), model)
    seeds = _liquid_seeds(s, intervals)

    for etaL in seeds
        cL = etaL / s.D
        al = _energy(liquid, _radial(cL) * liquid.D)
        _mechanical(al) > 0.0 || continue

        # At low vapor density the excess vapor chemical potentials
        # vanish. This supplies an initial relative volatility and
        # vapor-density estimate without requiring critical constants.
        for fraction in (1.0, 0.5, 0.0)
            t = fraction * al.x
            y, kl = _vapor_composition(x, t)
            vs = _isotherm(T, y, model)
            vb = _branches(vs)
            vapor_limit = length(vb) > 1 ? 0.90 * first(vb)[2] : 0.13

            logratio = al.v + al.r + (y[1] - x[1]) * al.x - kl
            idealV = cL * exp(clamp(logratio, -650.0, 0.0))
            cV = min(1.10 * idealV, 0.72 * cL, vapor_limit / vs.D)

            answer = _bubble_newton(T, x, model, liquid, liquid_lo, cL, cV, t)
            answer !== nothing && return answer

            # A second starting density helps for liquids whose ideal
            # vapor estimate is inaccurate near the critical region.
            if fraction == 1.0
                alternate = min(0.45 * cL, 0.75 * vapor_limit / vs.D)
                answer = _bubble_newton(T, x, model, liquid, liquid_lo,
                                        cL, alternate, t)
                answer !== nothing && return answer
            end
        end
    end

    throw(ErrorException("No distinct, stable binary bubble-point solution converged at the specified temperature and composition"))
end