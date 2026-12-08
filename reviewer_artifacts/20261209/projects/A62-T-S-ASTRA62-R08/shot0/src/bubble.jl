# Binary vapor-liquid equilibrium at specified T and liquid composition.
#
# Unknowns are log(rho_L), log(rho_V), and log(y1/y2). A Newton step
# enforces equal pressure and equal chemical potentials. Working directly
# in density avoids a log of a nearly zero liquid compressibility factor.

@inline function _logistic_pair(w)
    if w >= 0.0
        t = exp(-w)
        return (1.0 / (1.0 + t), t / (1.0 + t))
    else
        t = exp(w)
        return (t / (1.0 + t), 1.0 / (1.0 + t))
    end
end

@inline function _logsum(a, b)
    c = max(a, b)
    return c + log1p(exp(min(a, b) - c))
end

function _phase_point(f, T, s, x, eta)
    rho = eta / s.volume
    a, zr = _eos(s, eta)
    _, slope = _pressure_slope(s, eta)
    ax, zx = _composition_derivatives(f, T, x, rho)
    return (rho=rho, eta=eta, a=a, z=1.0 + zr, zr=zr,
            slope=slope, ax=ax, zx=zx)
end

# d(a_x)/d(logit(x1)) at constant molar density. A central difference
# of complex-step first derivatives is only used to form the Jacobian.
function _ax_logit_derivative(f, T, w, rho)
    h = 1.0e-4
    xp = _logistic_pair(w + h)
    xm = _logistic_pair(w - h)
    ap, _ = _composition_derivatives(f, T, xp, rho)
    am, _ = _composition_derivatives(f, T, xm, rho)
    return (ap - am) / (2.0 * h)
end

function _bubble_trial(f, T, x, sl, interval, wx, endpoint,
                       eta_l, rho_v, w)
    lo, hi = interval
    if !(lo < eta_l < hi && rho_v > 0.0 && isfinite(rho_v) &&
         isfinite(w) && abs(w) < 740.0)
        return nothing
    end
    y = endpoint ? (x[1], x[2]) : _logistic_pair(w)
    sv = _isotherm(f, T, y)
    eta_v = sv.volume * rho_v
    if !(0.0 < eta_v < ETA_MAX)
        return nothing
    end
    q = rho_v * sl.volume / eta_l
    # Exclude the continuous family of trivial identical-phase solutions.
    if !(0.0 < q < 1.0 - 1.0e-7)
        return nothing
    end

    l = _phase_point(f, T, sl, x, eta_l)
    v = _phase_point(f, T, sv, y, eta_v)
    if !(l.slope > 0.0 && v.slope > 0.0 && v.z > 0.0)
        return nothing
    end

    fp = l.z - q * v.z
    if endpoint
        difference = 0.0
        mixing = 0.0
    else
        difference = w - wx + v.ax - l.ax
        mixing = y[1] * (log(y[1]) - log(x[1])) +
                 y[2] * (log(y[2]) - log(x[2]))
    end

    # Vapor-composition-weighted difference of dimensionless chemical
    # potentials, including the ideal log-density contribution.
    g = log(q) + mixing + v.a + v.zr - l.a - l.zr -
        (y[1] - x[1]) * l.ax
    merit = max(abs(fp), abs(g), abs(difference))
    isfinite(merit) || return nothing
    return (l=l, v=v, y=y, q=q, fp=fp, g=g, difference=difference,
            merit=merit, w=w, sv=sv)
end

# Eliminate the pressure equation from the two chemical potential
# equations. K=d(rho*Z)/d(rho) and E=dZ/dx1 at fixed density.
function _bubble_step(f, T, x, state, endpoint)
    l, v, y, q = state.l, state.v, state.y, state.q
    h = l.slope + (y[1] - x[1]) * l.zx
    den = l.slope - q * h
    abs(den) > 1.0e-15 || return nothing
    dl = (-state.fp - q * state.g) / den
    j = -state.g + h * dl
    if endpoint
        dv = j / v.slope
        dw = 0.0
    else
        d = y[1] * y[2]
        b = 1.0 + _ax_logit_derivative(f, T, state.w, v.rho)
        det = v.slope * b - d * v.zx^2
        abs(det) > 1.0e-15 || return nothing
        rhs = -state.difference + l.zx * dl
        dv = (b * j - d * v.zx * rhs) / det
        dw = (v.slope * rhs - v.zx * j) / det
    end
    all(isfinite, (dl, dv, dw)) || return nothing
    return dl, dv, dw
end

function _bubble_result(f, T, x, state, endpoint)
    l, v, y = state.l, state.v, state.y
    # Verify that the vapor is on the lowest stable density branch.
    vapor_interval = first(_branches(state.sv))
    if v.eta > vapor_interval[2] + 1.0e-10
        return nothing
    end
    if !endpoint
        b = 1.0 + _ax_logit_derivative(f, T, state.w, v.rho)
        if v.slope * b - y[1] * y[2] * v.zx^2 < -1.0e-8
            return nothing
        end
    end
    pressure = R * T * v.rho * v.z
    if !(isfinite(pressure) && pressure > 0.0)
        return nothing
    end
    # Check pressure closure with a floating-point allowance for
    # cancellation of repulsion and attraction on a dense liquid root.
    pressure_error = abs(state.fp)
    allowance = max(2.0e-9 * state.q * v.z,
                    256.0 * eps(Float64) * max(1.0, l.slope))
    pressure_error <= allowance || return nothing
    state.merit <= 5.0e-10 || return nothing
    normalized_y = [y[1], y[2]]
    normalized_y ./= sum(normalized_y)
    return (P_Pa=pressure, y_vapor=normalized_y,
            rho_liquid_mol_m3=l.rho, rho_vapor_mol_m3=v.rho,
            converged=true)
end

function _bubble_newton(f, T, x, sl, interval, wx, endpoint,
                        eta0, rv0, w0)
    state = _bubble_trial(f, T, x, sl, interval, wx, endpoint,
                          eta0, rv0, w0)
    state === nothing && return nothing

    for iteration in 1:100
        if state.merit < 2.0e-11
            result = _bubble_result(f, T, x, state, endpoint)
            result !== nothing && return result
        end

        direction = _bubble_step(f, T, x, state, endpoint)
        direction === nothing && return nothing
        dl, dv, dw = direction

        # Limit extrapolation in the logarithmic coordinates and
        # backtrack until the physical residual decreases.
        damping = 1.0 / max(1.0, abs(dl) / 0.25,
                           abs(dv) / 1.5, abs(dw) / 4.0)
        accepted = false
        for backtrack in 1:32
            e = state.l.eta * exp(damping * dl)
            rv = state.v.rho * exp(damping * dv)
            w = state.w + damping * dw
            candidate = _bubble_trial(f, T, x, sl, interval, wx,
                                      endpoint, e, rv, w)
            if candidate !== nothing &&
               candidate.merit < state.merit * (1.0 - 1.0e-4 * damping)
                state = candidate
                accepted = true
                break
            end
            damping *= 0.5
        end
        if !accepted
            return _bubble_result(f, T, x, state, endpoint)
        end
    end
    return _bubble_result(f, T, x, state, endpoint)
end

# Starting from a liquid state, ideal vapor chemical potentials give
# a useful first approximation to both vapor density and composition.
function _bubble_seed(f, T, x, sl, interval, wx, endpoint, eta_l,
                      vapor_scale, composition_shift)
    l = _phase_point(f, T, sl, x, eta_l)
    if endpoint
        w = 0.0
        y = (x[1], x[2])
        logq = l.a + l.zr
    else
        w = clamp(wx + l.ax + composition_shift, -700.0, 700.0)
        y = _logistic_pair(w)
        logq = l.a + l.zr +
               _logsum(log(x[1]) + x[2] * l.ax,
                       log(x[2]) - x[1] * l.ax)
    end

    sv = _isotherm(f, T, y)
    vbranch = first(_branches(sv))
    rv_limit = min(0.85 * vbranch[2] / sv.volume, 0.78 * l.rho)
    rv = min(l.rho * exp(clamp(logq, -690.0, 0.0)) * vapor_scale,
             rv_limit)
    if !(isfinite(rv) && rv > 0.0)
        return nothing
    end

    # Move the initial liquid toward the predicted vapor pressure.
    target_l = _scaled_pressure(sv, rv * sv.volume) *
               sl.volume / sv.volume
    if target_l > 0.0
        adjusted = _root_on_branch(sl, target_l, interval)
        if adjusted !== nothing && interval[1] < adjusted < interval[2]
            eta_l = adjusted
        end
    end
    return _bubble_newton(f, T, x, sl, interval, wx, endpoint,
                          eta_l, rv, w)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute a binary isothermal bubble point from pressure and component
fugacity equality. Pure-composition endpoints are supported. Return
`converged=false` with NaN outputs if no separated solution is found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    f, x = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    _positive_vector(molar_mass_g_mol, 2, "molar_mass_g_mol")

    failure = (P_Pa=NaN, y_vapor=[NaN, NaN],
               rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
               converged=false)

    endpoint = x[1] == 0.0 || x[2] == 0.0
    wx = endpoint ? 0.0 : log(x[1]) - log(x[2])
    sl = _isotherm(f, T, x)
    intervals = _branches(sl)
    interval = last(intervals)
    lo, hi = interval
    if _scaled_pressure(sl, hi) <= 0.0
        return failure
    end
    if endpoint && length(intervals) < 2
        return failure
    end

    # Prefer the zero-pressure liquid when it exists. Near the critical
    # region the liquid spinodal can have positive pressure.
    seeds = Float64[]
    if lo > 0.0
        e0 = _root_on_branch(sl, 0.0, interval)
        if e0 !== nothing && lo < e0 < hi
            push!(seeds, e0)
        end
        push!(seeds, lo + min(0.025, 0.15 * (hi - lo)))
        push!(seeds, lo + 0.28 * (hi - lo))
    else
        # A mixture can have a homogeneous isotherm without a density
        # loop at x while still admitting a vapor of different composition.
        for e in (0.35, 0.25, 0.16, 0.44, 0.10)
            if lo < e < hi
                push!(seeds, e)
            end
        end
    end

    for e in seeds
        result = _bubble_seed(f, T, x, sl, interval, wx, endpoint,
                              e, 1.0, 0.0)
        result !== nothing && return result
    end

    # Additional initial guesses cover less ideal vapor compositions.
    for scale in (0.45, 1.8)
        for shift in (0.0, 1.5, -1.5)
            endpoint && shift != 0.0 && continue
            for e in seeds
                result = _bubble_seed(f, T, x, sl, interval, wx,
                                      endpoint, e, scale, shift)
                result !== nothing && return result
            end
        end
    end
    return failure
end