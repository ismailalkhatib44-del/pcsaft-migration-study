# Binary isothermal coexistence is solved in log liquid density,
# log vapor density and vapor log mole-fraction ratio. Equality of
# chemical potentials is imposed in density variables so intermediate
# liquid pressures may pass through zero.

@inline function _fractions(s)
    if s >= 0.0
        t = exp(-s)
        return (inv(1.0 + t), t / (1.0 + t))
    else
        t = exp(s)
        return (t / (1.0 + t), inv(1.0 + t))
    end
end

@inline _logratio(x) = log(x[1]) - log(x[2])

function _bubble_point_data(fl, T, x, rho, pure)
    c = _mix(fl, T, x)
    eta = rho * c.b
    if !(isfinite(eta) && 0.0 < eta < ETA_MAX)
        return nothing
    end
    z = _z(c, eta)
    a = _alpha(c, eta)
    B = _slope(c, eta)
    if pure
        ax, C = 0.0, 0.0
    else
        ax, C = _composition_derivatives(fl, T, x, rho)
    end
    all(isfinite, (z, a, B, ax, C)) || return nothing
    return (rho=rho, eta=eta, z=z, a=a, B=B, ax=ax, C=C)
end

# d(alpha_x)/d(logit(x)) at fixed density. The inner derivative is
# complex-step, and this outer central difference is used only in the
# Newton Jacobian and local stability test.
function _ax_logit_derivative(fl, T, s, rho)
    h = 2.0e-5
    ap, _ = _composition_derivatives(fl, T, _fractions(s + h), rho)
    am, _ = _composition_derivatives(fl, T, _fractions(s - h), rho)
    return (ap - am) / (2.0 * h)
end

function _coexistence(fl, T, x, sx, pure, l, v, s)
    if !(isfinite(l) && isfinite(v) && isfinite(s) &&
         -700.0 < v < l < 700.0 && abs(s) < 700.0)
        return nothing
    end
    y = pure ? x : _fractions(s)
    L = _bubble_point_data(fl, T, x, exp(l), pure)
    V = _bubble_point_data(fl, T, y, exp(v), pure)
    (L === nothing || V === nothing) && return nothing
    (L.B > 0.0 && V.B > 0.0 && V.z > 0.0) || return nothing

    r = exp(v - l)
    dp = L.z - r * V.z
    f = l - v + L.a - V.a + L.z - V.z
    g = 0.0
    if !pure
        f += y[1] * (log(x[1]) - log(y[1])) +
             y[2] * (log(x[2]) - log(y[2])) +
             (y[1] - x[1]) * L.ax
        g = sx - s + L.ax - V.ax
    end
    score = max(abs(dp), abs(f), abs(g))
    isfinite(score) || return nothing
    return (L=L, V=V, y=y, r=r, dp=dp, f=f, g=g, score=score)
end

function _bubble_candidate(fl, T, x, sx, pure, state, s, liquid_branches)
    L, V, y = state.L, state.V, state.y
    # Reject the trivial identical-phase solution and unstable phases.
    separation = 1.0 - state.r
    separation > 1.0e-4 || return nothing
    L.eta > V.eta || return nothing
    L.eta >= liquid_branches[end][1] - 1.0e-9 || return nothing
    (L.z > 0.0 && V.z > 0.0) || return nothing
    if !pure
        dl = _ax_logit_derivative(fl, T, sx, L.rho)
        dv = _ax_logit_derivative(fl, T, s, V.rho)
        stabL = 1.0 + dl - x[1] * x[2] * L.C^2 / L.B
        stabV = 1.0 + dv - y[1] * y[2] * V.C^2 / V.B
        (stabL > 0.0 && stabV > 0.0) || return nothing
    end

    cv = _mix(fl, T, y)
    vapor_branches = _branches(cv)
    V.eta <= vapor_branches[1][2] + 1.0e-9 || return nothing
    P = R * T * V.rho * V.z
    (isfinite(P) && P > 0.0) || return nothing
    # Pressure matching is checked independently of the chemical
    # potential residual. Permit a roundoff floor on the liquid side.
    mismatch = abs(L.rho * L.z - V.rho * V.z)
    mismatch <= 5.0e-8 * V.rho * V.z + 5.0e-13 * L.rho || return nothing
    return (P_Pa=P, y_vapor=[y[1], y[2]],
            rho_liquid_mol_m3=L.rho, rho_vapor_mol_m3=V.rho,
            converged=true)
end

function _bubble_newton(fl, T, x, sx, pure, l, v, s, liquid_branches)
    current = _coexistence(fl, T, x, sx, pure, l, v, s)
    current === nothing && return nothing

    for iteration in 1:85
        L, V = current.L, current.V
        y = current.y
        r = current.r
        # B = d(rho*Z)/d(rho), C = dZ/dx at fixed density.
        # Contract the two chemical equations with y, then subtract
        # them. This eliminates the composition term from the weighted
        # equation and gives a scalar Schur complement for each step.
        A = L.B + (y[1] - x[1]) * L.C
        D = L.B - r * A
        abs(D) > 1.0e-14 || return nothing
        dl = (r * current.f - current.dp) / D
        t = current.f + A * dl
        ds = 0.0
        w = y[1] * y[2]
        if !pure
            ax_s = _ax_logit_derivative(fl, T, s, V.rho)
            denom = 1.0 + ax_s - w * V.C^2 / V.B
            abs(denom) > 1.0e-13 || return nothing
            ds = (current.g + L.C * dl - V.C * t / V.B) / denom
        end
        dv = (t - V.C * w * ds) / V.B
        all(isfinite, (dl, dv, ds)) || return nothing

        if current.score <= 3.0e-11 &&
           abs(current.dp) <= 2.0e-10 * r * V.z + 2.0e-13 &&
           max(abs(dl), abs(dv), abs(ds)) < 2.0e-7
            return _bubble_candidate(fl, T, x, sx, pure, current, s,
                                     liquid_branches)
        end

        scale = max(1.0, abs(dl) / 0.45, abs(dv) / 2.5, abs(ds) / 4.0)
        step = inv(scale)
        accepted = false
        for backtrack in 1:35
            nl = l + step * dl
            nv = v + step * dv
            ns = s + step * ds
            if nl - nv > 1.0e-5
                trial = _coexistence(fl, T, x, sx, pure, nl, nv, ns)
                if trial !== nothing &&
                   (trial.score < current.score * (1.0 - 1.0e-4 * step) ||
                    trial.score < 3.0e-14)
                    l, v, s = nl, nv, ns
                    current = trial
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

# Starting liquid densities use the high-density branch, its
# zero-pressure crossing where available, and interior packing fractions.
function _liquid_seeds(c, branches)
    lo, hi = branches[end]
    seeds = Float64[]
    pmin = _reduced_pressure(c, lo)
    pmax = _reduced_pressure(c, hi)
    if lo > 0.0
        if pmin <= 0.0 && pmax > 0.0
            e0 = _invert(c, 0.0, lo, hi)
            isfinite(e0) && push!(seeds, e0)
        end
        if length(branches) >= 2
            pv = _reduced_pressure(c, branches[1][2])
            lower = max(0.0, pmin)
            if pv > lower
                for fraction in (0.35, 0.8, 0.05)
                    et = _invert(c, lower + fraction * (pv - lower), lo, hi)
                    isfinite(et) && push!(seeds, et)
                end
            end
        end
        push!(seeds, lo + 0.025 * (hi - lo))
        push!(seeds, lo + 0.12 * (hi - lo))
    end
    for e in (0.36, 0.30, 0.24, 0.42, 0.18, 0.12, 0.48, 0.08, 0.54)
        lo < e < hi && push!(seeds, e)
    end
    return unique(seeds)
end

function _bubble_failure()
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from pressure and chemical
potential equality. Pure endpoints use the corresponding saturation
equations. A failure to find distinct admissible phases returns
converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    fl, x = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    fl.n == 2 || throw(ArgumentError("bubble_point requires two components"))
    _positive_pair(molar_mass_g_mol, 2, "molar mass")
    pure = x[1] == 0.0 || x[2] == 0.0
    sx = pure ? 0.0 : _logratio(x)
    cl = _mix(fl, T, x)
    branches = _branches(cl)
    pure && length(branches) < 2 && return _bubble_failure()
    seeds = _liquid_seeds(cl, branches)

    # First use the ideal-vapor limit of the liquid chemical potentials
    # to predict both vapor composition and vapor number density.
    for eta in seeds
        rhoL = eta / cl.b
        L = _bubble_point_data(fl, T, x, rhoL, pure)
        (L === nothing || L.B <= 0.0) && continue
        s0 = pure ? 0.0 : clamp(sx + L.ax, -600.0, 600.0)
        y0 = pure ? x : _fractions(s0)
        cv = _mix(fl, T, y0)
        logfactor = L.a + L.z - 1.0
        if !pure
            # log(sum(x_i*exp((delta_i1-x1)*alpha_x)))
            u1 = log(x[1]) + x[2] * L.ax
            u2 = log(x[2]) - x[1] * L.ax
            umax = max(u1, u2)
            logfactor += umax + log(exp(u1 - umax) + exp(u2 - umax))
        end
        rhoIdeal = rhoL * exp(clamp(logfactor, -600.0, 50.0))
        upper = min(0.75 * rhoL, 0.105 / cv.b)
        rhoV = min(rhoIdeal, upper)
        if rhoV > 0.0
            for shrink in 1:18
                ev = rhoV * cv.b
                if _slope(cv, ev) > 0.0 && _z(cv, ev) > 0.0
                    break
                end
                rhoV *= 0.55
            end
            result = _bubble_newton(fl, T, x, sx, pure, log(rhoL),
                                    log(rhoV), s0, branches)
            result !== nothing && return result
        end

        # Match the initial pressure on the low-density branch when
        # the liquid estimate has a positive pressure.
        if L.z > 0.0
            vb = _branches(cv)
            ev = _invert(cv, rhoL * L.z * cv.b, vb[1][1], vb[1][2])
            if isfinite(ev) && 0.0 < ev / cv.b < rhoL
                result = _bubble_newton(fl, T, x, sx, pure, log(rhoL),
                                        log(ev / cv.b), s0, branches)
                result !== nothing && return result
            end
        end
    end

    # Multistart fallback for dense vapors and mixtures containing a
    # supercritical component. Both enrichment directions are explored.
    shifts = pure ? (0.0,) : (0.0, 1.5, -1.5, 3.5, -3.5, 6.0, -6.0)
    for shift in shifts
        s0 = pure ? 0.0 : clamp(sx + shift, -600.0, 600.0)
        y0 = pure ? x : _fractions(s0)
        cv = _mix(fl, T, y0)
        vb = _branches(cv)
        vmax = vb[1][2]
        for eta in seeds
            rhoL = eta / cl.b
            for ev in (min(0.025, 0.5 * vmax),
                       min(0.075, 0.8 * vmax),
                       min(0.15, 0.95 * vmax),
                       min(0.002, 0.2 * vmax))
                rhoV = ev / cv.b
                0.0 < rhoV < 0.995 * rhoL || continue
                result = _bubble_newton(fl, T, x, sx, pure, log(rhoL),
                                        log(rhoV), s0, branches)
                result !== nothing && return result
            end
        end
    end
    return _bubble_failure()
end