# Isothermal coexistence is solved directly in log liquid density,
# log vapor density and vapor log odds. Equality of chemical potentials
# is expressed with number-density ratios, avoiding log(Z) at trial
# liquid densities where the calculated pressure can be negative.

@inline function vapor_fractions(w)
    if w >= 0.0
        t = exp(-w)
        return (1.0 / (1.0 + t), t / (1.0 + t))
    else
        t = exp(w)
        return (t / (1.0 + t), 1.0 / (1.0 + t))
    end
end

@inline function logsumexp2(a, b)
    return max(a, b) + log1p(exp(-abs(a - b)))
end

@inline function stability_determinant(props, x)
    u = x[1] * x[2]
    return props.D * (1.0 + u * props.g2) - u * props.W^2
end

function coexistence_trial(f, T, x, cl, l, v, w, endpoint)
    all(isfinite, (l, v, w)) || return nothing
    l - v > 1.0e-7 || return nothing
    abs(w) <= 700.0 || return nothing
    rl, rv = exp(l), exp(v)
    isfinite(rl) && 0.0 < rv < rl || return nothing
    y = endpoint ? x : vapor_fractions(w)
    cv = prepare(f, T, y)
    el, ev = rl * cl.volume, rv * cv.volume
    0.0 < ev < el < ETA_MAX || return nothing

    L = phase_derivatives(f, T, x, rl, cl)
    V = phase_derivatives(f, T, y, rv, cv)
    L.D > 0.0 && V.D > 0.0 && V.Z > 0.0 || return nothing
    detv = stability_determinant(V, y)
    detv > 0.0 || return nothing

    ratio = rv / rl
    fp = L.Z - ratio * V.Z
    common = l - v + L.a - V.a + L.zr - V.zr
    if endpoint
        fm = common
        fd = 0.0
    else
        # Vapor-weighted mean and difference of the two chemical
        # potential residuals form a well-scaled equivalent system.
        fm = common + (y[1] - x[1]) * L.g +
             y[1] * (log(x[1]) - log(y[1])) +
             y[2] * (log(x[2]) - log(y[2]))
        fd = log(x[1]) - log(x[2]) - w + L.g - V.g
    end
    score = max(abs(fp), abs(fm), abs(fd))
    isfinite(score) && isfinite(detv) || return nothing
    return (L=L, V=V, y=y, ratio=ratio, fp=fp, fm=fm, fd=fd,
            score=score, detv=detv, rl=rl, rv=rv, cv=cv)
end

function coexistence_step(s, x, endpoint)
    L, V, y = s.L, s.V, s.y
    t = s.ratio
    B = L.D + (y[1] - x[1]) * L.W
    den = t * B - L.D
    abs(den) > 1.0e-15 || return nothing
    dl = (s.fp - t * s.fm) / den
    a = s.fm + B * dl
    if endpoint
        dv = a / V.D
        dw = 0.0
    else
        b = s.fd + L.W * dl
        u = y[1] * y[2]
        dv = ((1.0 + u * V.g2) * a - u * V.W * b) / s.detv
        dw = (V.D * b - V.W * a) / s.detv
    end
    all(isfinite, (dl, dv, dw)) || return nothing
    return dl, dv, dw
end

function confirm_bubble(f, T, x, cl, intervals, s, endpoint)
    P = R * T * s.rv * s.V.Z
    isfinite(P) && P > 0.0 || return nothing
    s.rl > s.rv * 1.0001 || return nothing
    stability_determinant(s.L, x) > 0.0 || return nothing

    # Re-solve the two pressure equations independently and verify
    # that the candidate occupies the outer density branches.
    lr = density_roots(cl, P * cl.volume / (R * T), intervals)
    vr = density_roots(s.cv, P * s.cv.volume / (R * T))
    (isempty(lr) || isempty(vr)) && return nothing
    rl = lr[end] / cl.volume
    rv = vr[1] / s.cv.volume
    abs(log(rl / s.rl)) < 2.0e-6 || return nothing
    abs(log(rv / s.rv)) < 2.0e-6 || return nothing
    w = endpoint ? 0.0 : log(s.y[1]) - log(s.y[2])
    check = coexistence_trial(f, T, x, cl, log(rl), log(rv), w, endpoint)
    check === nothing && return nothing
    check.score < 2.0e-8 || return nothing
    stability_determinant(check.L, x) > 0.0 || return nothing
    y = [check.y[1], check.y[2]]
    y ./= sum(y)
    return (P_Pa=P, y_vapor=y, rho_liquid_mol_m3=rl,
            rho_vapor_mol_m3=rv, converged=true)
end

function solve_coexistence(f, T, x, cl, intervals, l, v, w, endpoint)
    s = coexistence_trial(f, T, x, cl, l, v, w, endpoint)
    s === nothing && return nothing
    for _ in 1:75
        step = coexistence_step(s, x, endpoint)
        step === nothing && return nothing
        dl, dv, dw = step
        if s.score < 3.0e-10 && max(abs(dl), abs(dv), abs(dw)) < 2.0e-7
            return confirm_bubble(f, T, x, cl, intervals, s, endpoint)
        end

        scale = max(1.0, abs(dl) / 0.30, abs(dv) / 2.0, abs(dw) / 5.0)
        alpha = inv(scale)
        accepted = false
        for _ in 1:24
            nl, nv, nw = l + alpha * dl, v + alpha * dv, w + alpha * dw
            candidate = coexistence_trial(f, T, x, cl, nl, nv, nw, endpoint)
            if candidate !== nothing &&
               candidate.score < s.score * (1.0 - 1.0e-4 * alpha)
                l, v, w = nl, nv, nw
                s = candidate
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function liquid_seeds(cl, intervals)
    seeds = Float64[]
    # A dense root near zero pressure supplies a useful liquid estimate.
    # Higher reduced pressures also cover mixtures above a component's
    # critical temperature and liquid branches with positive minima.
    for target in (1.0e-5, 0.005, 0.025, 0.065, 0.15, 0.35, 0.75)
        roots = density_roots(cl, target, intervals)
        if !isempty(roots) && roots[end] > 0.035
            push!(seeds, roots[end])
        end
    end
    for e in (0.40, 0.33, 0.275, 0.22, 0.17, 0.13, 0.095, 0.065, 0.48)
        if slope(cl, e) > 0.0
            push!(seeds, e)
        end
    end
    return seeds
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary vapor-liquid bubble point using equality
of pressure and component fugacities. Pure endpoints are supported.
An unsuccessful search returns converged=false and NaN-valued outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive(T_K, "temperature")
    f, x = inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(DimensionMismatch("Bubble calculation requires two components"))
    positive_vector(molar_mass_g_mol, 2, "molar mass")
    endpoint = x[1] == 0.0 || x[2] == 0.0
    cl = prepare(f, T, x)
    intervals = stable_intervals(cl)
    seeds = liquid_seeds(cl, intervals)
    wx = endpoint ? 0.0 : log(x[1]) - log(x[2])

    for el in seeds
        rl = el / cl.volume
        l = log(rl)
        L = phase_derivatives(f, T, x, rl, cl)
        L.D > 0.0 || continue
        if endpoint
            wideal = 0.0
            videal = l + L.a + L.zr
        else
            wideal = clamp(wx + L.g, -690.0, 690.0)
            u1 = log(x[1]) + x[2] * L.g
            u2 = log(x[2]) - x[1] * L.g
            videal = l + L.a + L.zr + logsumexp2(u1, u2)
        end

        # Start with the ideal-vapor chemical-potential estimate.
        # Additional starts reduce dependence on the initial phase split.
        starts = endpoint ? ((0.0, 0.055), (0.0, 0.012), (0.0, 0.10)) :
                 ((wideal, 0.055), (wideal, 0.012),
                  (0.5 * (wideal + wx), 0.075),
                  (wx, 0.025), (wideal, 0.12))
        for (w, evmax) in starts
            y = endpoint ? x : vapor_fractions(w)
            cv = prepare(f, T, y)
            vmax = min(l + log(0.75), log(min(evmax, 0.8 * el) / cv.volume))
            v = min(videal, vmax)
            isfinite(v) || continue
            # Shrink a gas guess that lies in an unstable region.
            for _ in 1:12
                trial = coexistence_trial(f, T, x, cl, l, v, w, endpoint)
                trial !== nothing && break
                v -= log(2.0)
            end
            result = solve_coexistence(f, T, x, cl, intervals, l, v, w, endpoint)
            result !== nothing && return result
        end
    end

    return (P_Pa=NaN, y_vapor=[NaN, NaN], rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN, converged=false)
end