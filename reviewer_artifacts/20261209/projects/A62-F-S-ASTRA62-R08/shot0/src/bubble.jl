# Isothermal binary coexistence at specified liquid composition.
#
# The independent variables are log(rhoL), log(rhoV) and the change w in
# the composition log odds from liquid to vapor. The equations enforce
# equality of pressure and both chemical potentials. Using chemical
# potentials referenced to density avoids taking log(Z) during trial
# steps where a liquid pressure may temporarily be negative.

function _bubble_failure()
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false)
end

function _vapor_composition(x, w)
    if x[1] == 0.0 || x[2] == 0.0
        return x, 0.0
    end

    # y1/y2 = (x1/x2) exp(w). Normalize using a log-sum-exp.
    l1 = log(x[1]) + w
    l2 = log(x[2])
    high = max(l1, l2)
    b1 = exp(l1 - high)
    b2 = exp(l2 - high)
    total = b1 + b2
    return (b1 / total, b2 / total), high + log(total)
end

function _bubble_trial(T, x, mix, liquid_curve, rl, rv, w)
    isfinite(rl) && isfinite(rv) && isfinite(w) || return nothing
    0.0 < rv < rl || return nothing

    ratio = rv / rl
    ratio < 1.0 - 1.0e-8 || return nothing
    0.0 < rl * liquid_curve.pack.v < MAX_PACKING || return nothing

    endpoint = x[1] == 0.0 || x[2] == 0.0
    endpoint && (w = 0.0)
    y, logsum = _vapor_composition(x, w)
    if !endpoint && (y[1] == 0.0 || y[2] == 0.0)
        return nothing
    end

    vapor_curve = _composition_curve(T, y, mix)
    0.0 < rv * vapor_curve.pack.v < MAX_PACKING || return nothing

    al = _at_density(liquid_curve, rl)
    av = _at_density(vapor_curve, rv)
    _finite_jet(al) && _finite_jet(av) || return nothing

    sl = _slope(al)
    sv = _slope(av)
    sl > 0.0 && sv > 0.0 || return nothing

    zl = 1.0 + al.r
    zv = 1.0 + av.r
    zv > 0.0 || return nothing

    # f0 is the pressure difference scaled by rhoL*RT.
    # f1 is the vapor-mole-fraction weighted chemical potential difference.
    # f2 is the difference between the two component equations.
    f0 = zl - ratio * zv
    f1 = log(ratio) + y[1] * w - logsum +
         av.v + av.r - al.v - al.r - (y[1] - x[1]) * al.c
    f2 = endpoint ? 0.0 : w + av.c - al.c

    all(isfinite, (f0, f1, f2)) || return nothing

    # Deflate coincident-phase solutions during the line search.
    gap = 1.0 - ratio
    merit = sqrt(f0 * f0 + f1 * f1 + f2 * f2) / (gap * sqrt(gap))

    return (rl=rl, rv=rv, w=w, y=y, ratio=ratio,
            al=al, av=av, sl=sl, sv=sv,
            f0=f0, f1=f1, f2=f2, merit=merit)
end

function _bubble_step(point, x)
    # For a phase, S = (dP/drho)/(RT), C = rho * alpha_rho,x,
    # and H = 1 + x1*x2*alpha_x,x. Elimination of the pressure row
    # leaves a two-by-two vapor response matrix.
    r = point.ratio
    y = point.y
    xy = y[1] * y[2]
    cl = point.al.rc
    cv = point.av.rc
    sl = point.sl
    sv = point.sv
    hv = 1.0 + xy * point.av.cc

    liquid_response = sl + (y[1] - x[1]) * cl
    denom = sl - r * liquid_response
    determinant = sv * hv - xy * cv * cv

    if !isfinite(denom) || !isfinite(determinant) ||
       abs(denom) < 1.0e-15 || abs(determinant) < 1.0e-15
        return nothing
    end

    dl = -(point.f0 + r * point.f1) / denom
    b1 = -point.f1 + liquid_response * dl
    b2 = -point.f2 + cl * dl
    dv = (hv * b1 - xy * cv * b2) / determinant
    dw = (sv * b2 - cv * b1) / determinant

    if x[1] == 0.0 || x[2] == 0.0
        dw = 0.0
    end

    all(isfinite, (dl, dv, dw)) || return nothing
    return dl, dv, dw
end

function _bubble_newton(T, x, mix, liquid_curve, rl, rv, w)
    current = _bubble_trial(T, x, mix, liquid_curve, rl, rv, w)
    current === nothing && return nothing

    for iteration in 1:85
        r = current.ratio
        gap = 1.0 - r
        pressure_error = abs(current.f0)
        pressure_limit = 2.0e-11 * r * (1.0 + current.av.r) +
                         128.0 * eps(Float64) * max(1.0, current.sl)
        chemical_error = max(abs(current.f1), abs(current.f2))

        if pressure_error <= pressure_limit &&
           chemical_error <= 2.0e-11 * gap &&
           current.merit < 2.0e-7
            return current
        end

        step = _bubble_step(current, x)
        step === nothing && return nothing
        dl, dv, dw = step
        scale = min(1.0, 0.35 / max(abs(dl), 1.0e-300),
                    2.5 / max(abs(dv), 1.0e-300),
                    5.0 / max(abs(dw), 1.0e-300))

        accepted = false
        for backtrack in 1:28
            rl_new = current.rl * exp(scale * dl)
            rv_new = current.rv * exp(scale * dv)
            w_new = current.w + scale * dw

            trial = _bubble_trial(T, x, mix, liquid_curve,
                                  rl_new, rv_new, w_new)
            if trial !== nothing &&
               trial.merit < current.merit * (1.0 - 1.0e-4 * scale)
                current = trial
                accepted = true
                break
            end
            scale *= 0.5
        end

        if !accepted
            # Very small pressure residuals can be limited by rounding
            # of the liquid density rather than by the Newton step.
            if pressure_error <= 5.0 * pressure_limit &&
               chemical_error < 2.0e-10 * gap &&
               current.merit < 2.0e-7
                return current
            end
            return nothing
        end
    end

    return nothing
end

function _phase_stable(a, fractions)
    q = fractions[1] * fractions[2]
    s = _slope(a)
    return s > 0.0 && s * (1.0 + q * a.cc) - q * a.rc * a.rc > 0.0
end

function _verify_bubble(T, x, mix, curve, branches, point)
    point === nothing && return nothing
    rl = point.rl
    rv = point.rv
    y = point.y
    0.0 < rv < rl * (1.0 - 1.0e-6) || return nothing
    _phase_stable(point.al, x) || return nothing
    _phase_stable(point.av, y) || return nothing

    P = R * T * rv * (1.0 + point.av.r)
    isfinite(P) && P > 0.0 || return nothing

    # Confirm that the phases are the outer mechanical roots at the
    # pressure obtained from the vapor. This rejects intermediate roots
    # and provides an independent pressure-inversion check.
    target_l = P * curve.pack / (R * T)
    roots_l = _roots(curve, target_l, branches)
    isempty(roots_l) && return nothing
    liquid = last(roots_l) / curve.pack

    vapor_curve = _isotherm(T, y, mix)
    target_v = P * vapor_curve.pack / (R * T)
    roots_v = _roots(vapor_curve, target_v, _branches(vapor_curve))
    isempty(roots_v) && return nothing
    vapor = first(roots_v) / vapor_curve.pack

    abs(liquid - rl) <= 2.0e-7 * rl || return nothing
    abs(vapor - rv) <= 2.0e-7 * rv || return nothing
    vapor < liquid * (1.0 - 1.0e-6) || return nothing

    # Check component fugacities again using the pressure-inverted roots.
    al = _at_density(_composition_curve(T, x, mix), liquid)
    av = _at_density(_composition_curve(T, y, mix), vapor)
    zl = P / (liquid * R * T)
    zv = P / (vapor * R * T)
    fl = _lnphi(al, x, zl, 2)
    fv = _lnphi(av, y, zv, 2)
    for i in 1:2
        if x[i] > 0.0
            y[i] > 0.0 || return nothing
            residual = log(x[i]) + fl[i] - log(y[i]) - fv[i]
            isfinite(residual) && abs(residual) < 2.0e-8 || return nothing
        end
    end

    return (P_Pa=P, y_vapor=[y[1], y[2]],
            rho_liquid_mol_m3=liquid,
            rho_vapor_mol_m3=vapor, converged=true)
end

function _seed_enrichment(T, x, mix, liquid_curve, rl, rv)
    endpoint = x[1] == 0.0 || x[2] == 0.0
    endpoint && return 0.0

    al = _at_density(liquid_curve, rl)
    w = clamp(al.c, -100.0, 100.0)

    # A few substitutions of the chemical potential difference provide
    # a vapor composition estimate before the coupled Newton solve.
    for iteration in 1:5
        y, unused = _vapor_composition(x, w)
        vc = _composition_curve(T, y, mix)
        rv * vc.pack.v < MAX_PACKING || break
        av = _at_density(vc, rv)
        isfinite(av.c) || break
        estimate = clamp(al.c - av.c, -150.0, 150.0)
        w = 0.35 * w + 0.65 * estimate
    end

    return w
end

function _attempt_bubble(T, x, mix, curve, liquid_curve, branches, rl, rv, w)
    point = _bubble_newton(T, x, mix, liquid_curve, rl, rv, w)
    return _verify_bubble(T, x, mix, curve, branches, point)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal binary vapor-liquid coexistence for a prescribed
liquid mole-fraction vector. The endpoint compositions reduce to
pure-component saturation. A failed search returns `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mix = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    mix.n == 2 ||
        throw(DimensionMismatch("bubble_point requires two components"))
    _molar_mass(molar_mass_g_mol, x, mix.n)

    curve = _isotherm(T, x, mix)
    liquid_curve = _composition_curve(T, x, mix)
    branches = _branches(curve)
    isempty(branches) && return _bubble_failure()
    dense = last(branches)
    endpoint = x[1] == 0.0 || x[2] == 0.0

    # A pure fluid needs separate positive-slope branches for coexistence.
    endpoint && length(branches) < 2 && return _bubble_failure()

    # At zero liquid pressure, the ideal-vapor chemical potential equation
    # gives a useful initial vapor density even for very low vapor pressures.
    if dense.lo > 0.0 && dense.plo <= 0.0 < dense.phi
        eta0 = _invert_branch(curve, dense, 0.0)
        if isfinite(eta0) && eta0 > 0.0
            rl = eta0 / curve.pack
            al = _at_density(liquid_curve, rl)
            w = endpoint ? 0.0 : clamp(al.c, -500.0, 500.0)
            y0, logsum = _vapor_composition(x, w)
            logratio = al.v + al.r - x[1] * w + logsum
            if isfinite(logratio)
                rv = rl * exp(clamp(logratio, -650.0, log(0.35)))
                answer = _attempt_bubble(T, x, mix, curve, liquid_curve,
                                         branches, rl, rv, w)
                answer !== nothing && return answer
            end
        end
    end

    # Shared pressure intervals provide near-critical starting points
    # without an empirical vapor-pressure correlation.
    if length(branches) >= 2
        dilute = first(branches)
        pmin = max(0.0, dense.plo)
        pmax = min(dilute.phi, dense.phi)
        if pmax > pmin
            for fraction in (0.5, 0.15, 0.85, 0.03)
                p = pmin + fraction * (pmax - pmin)
                el = _invert_branch(curve, dense, p)
                ev = _invert_branch(curve, dilute, p)
                isfinite(el) && isfinite(ev) && 0.0 < ev < el || continue
                rl = el / curve.pack
                rv = ev / curve.pack
                w = _seed_enrichment(T, x, mix, liquid_curve, rl, rv)
                answer = _attempt_bubble(T, x, mix, curve, liquid_curve,
                                         branches, rl, rv, w)
                answer !== nothing && return answer
            end
        end
    end

    # A mixture can exhibit coexistence even when the fixed-liquid-
    # composition isotherm has no van der Waals loop. Explore additional
    # density and composition seeds, always solving the full equations.
    for eta in (0.40, 0.32, 0.25, 0.20, 0.155, 0.48, 0.12,
                0.085, 0.055, 0.56, 0.64)
        dense.lo < eta < dense.hi || continue
        rl = eta / curve.pack
        al = _at_density(liquid_curve, rl)
        _finite_jet(al) && _slope(al) > 0.0 || continue

        predicted_ratio = clamp(1.25 * (1.0 + al.r), 0.015, 0.55)
        for ratio in (predicted_ratio, 0.06, 0.25, 0.50, 0.75, 0.005)
            rv = ratio * rl
            w = _seed_enrichment(T, x, mix, liquid_curve, rl, rv)
            answer = _attempt_bubble(T, x, mix, curve, liquid_curve,
                                     branches, rl, rv, w)
            answer !== nothing && return answer

            if !endpoint && ratio == 0.25 && abs(w) > 0.1
                answer = _attempt_bubble(T, x, mix, curve, liquid_curve,
                                         branches, rl, rv, 0.0)
                answer !== nothing && return answer
            end
        end
    end

    return _bubble_failure()
end