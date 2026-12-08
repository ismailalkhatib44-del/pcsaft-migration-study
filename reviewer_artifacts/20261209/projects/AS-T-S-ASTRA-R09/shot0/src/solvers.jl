# The derivative below is of eta*Z. Its sign is the sign of dP/drho.
function _mechanical(c, eta)
    e = complex(eta, COMPLEX_STEP)
    return imag(e * _point(c, e).Z) / COMPLEX_STEP
end

_redpressure(c, eta) = eta * _point(c, eta).Z

function _bisect(f, lower, upper; ftol = 1.0e-12, rtol = 2.0e-13)
    fl = f(lower)
    fu = f(upper)
    (isfinite(fl) && isfinite(fu)) || return nothing
    abs(fl) <= ftol && return lower
    abs(fu) <= ftol && return upper
    signbit(fl) == signbit(fu) && return nothing
    for iteration in 1:180
        middle = lower + (upper - lower) / 2.0
        fm = f(middle)
        isfinite(fm) || return nothing
        if abs(fm) <= ftol ||
           upper - lower <= rtol * max(abs(middle), 1.0e-12)
            return middle
        end
        if signbit(fm) == signbit(fl)
            lower = middle
            fl = fm
        else
            upper = middle
            fu = fm
        end
    end
    return nothing
end

# Spinodals partition an isotherm into monotone intervals. Searching these
# intervals avoids selecting the mechanically unstable middle density root.
function _turning_points(c)
    grid = vcat(
        0.0,
        exp.(range(log(1.0e-12), stop = log(0.02), length = 121)),
        collect(range(0.02, stop = ETA_MAX, length = 1001))[2:end],
    )
    turning = Float64[]
    left = grid[1]
    dl = _mechanical(c, left)
    for right in grid[2:end]
        dr = _mechanical(c, right)
        if isfinite(dl) && isfinite(dr)
            root = nothing
            if dl == 0.0
                root = left
            elseif dr == 0.0
                root = right
            elseif signbit(dl) != signbit(dr)
                root = _bisect(e -> _mechanical(c, e), left, right;
                               ftol = 1.0e-13)
            end
            if root !== nothing && 0.0 < root < ETA_MAX
                if isempty(turning) || abs(root - turning[end]) > 1.0e-10
                    push!(turning, root)
                end
            end
        end
        left = right
        dl = dr
    end
    return turning
end

function _density_on_interval(c, target, lower, upper)
    fl = _redpressure(c, lower) - target
    fu = _redpressure(c, upper) - target
    tolerance = max(abs(target) * 2.0e-13, 1.0e-300)
    abs(fl) <= tolerance && return lower
    abs(fu) <= tolerance && return upper
    (fl <= 0.0 && fu >= 0.0) || return nothing

    # For dilute vapor, target itself is an excellent initial eta, including
    # densities too small to find efficiently by pure bisection.
    eta = lower == 0.0 ? clamp(target, lower, upper) :
          lower + (upper - lower) * (-fl) / (fu - fl)
    if !(lower < eta < upper)
        eta = (lower + upper) / 2.0
    end
    best_eta = eta
    best_error = Inf
    for iteration in 1:140
        f = _redpressure(c, eta) - target
        isfinite(f) || return nothing
        if abs(f) < best_error
            best_eta = eta
            best_error = abs(f)
        end
        abs(f) <= tolerance && return eta
        if f < 0.0
            lower = eta
        else
            upper = eta
        end
        if upper - lower <= 4.0e-15 * max(abs(eta), 1.0e-14)
            return best_eta
        end
        derivative = _mechanical(c, eta)
        candidate = eta - f / derivative
        if !isfinite(candidate) || !(lower < candidate < upper)
            candidate = (lower + upper) / 2.0
        end
        if candidate == eta
            candidate = (lower + upper) / 2.0
        end
        eta = candidate
    end
    return nothing
end

function _density_roots(c, target, turning = _turning_points(c))
    target > 0.0 || return Float64[]
    boundaries = vcat(0.0, turning, ETA_MAX)
    roots = Float64[]
    for i in 1:(length(boundaries) - 1)
        lower, upper = boundaries[i], boundaries[i + 1]
        _mechanical(c, (lower + upper) / 2.0) > 0.0 || continue
        fl = _redpressure(c, lower) - target
        fu = _redpressure(c, upper) - target
        tolerance = max(target * 2.0e-13, 1.0e-300)
        if fl <= tolerance && fu >= -tolerance
            root = _density_on_interval(c, target, lower, upper)
            if root !== nothing && root > 0.0 && _mechanical(c, root) > 0.0
                if isempty(roots) ||
                   abs(root - roots[end]) > 1.0e-9 * max(root, roots[end], 1.0e-12)
                    push!(roots, root)
                end
            end
        end
    end
    return roots
end

function _failed_state(n, message)
    return (
        rho_mol_m3 = NaN,
        rho_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        Sres_TP_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        converged = false,
        message = message,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a homogeneous density root. `phase` is "vapor", "liquid", or "stable".
The first two select the least/greatest mechanically stable density;
"stable" minimizes molar Gibbs energy among homogeneous roots at fixed x.

`Sres_J_mol_K` is the fixed-(T,density) entropy departure, matching the
supplied public table. `Sres_TP_J_mol_K` additionally includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, composition, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(composition))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    selection = lowercase(String(phase))
    selection in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _context(T, composition, p)
    target = pressure * c.scale / (R * T)
    roots = _density_roots(c, target)
    isempty(roots) &&
        return _failed_state(length(composition), "No mechanically stable density root found")
    eta = roots[1]
    if selection == "liquid"
        eta = roots[end]
    elseif selection == "stable"
        gibbs = map(roots) do root
            v = _point(c, root)
            v.Z > 0.0 ? v.a + v.Z - 1.0 - log(v.Z) : Inf
        end
        eta = roots[argmin(gibbs)]
    end
    rho = eta / c.scale
    values = _thermo(T, rho, composition, p)
    values.Z > 0.0 ||
        return _failed_state(length(composition), "Density root has nonpositive Z")

    h = COMPLEX_STEP * T
    a_T = imag(_ares(complex(T, h), rho, composition, p)) / h
    Ares = R * T * values.a
    Hres = R * T * (-T * a_T + values.Z - 1.0)
    Sres = -R * (values.a + T * a_T)
    lnphi = values.mu .- log(values.Z)
    calculated_pressure = rho * R * T * values.Z
    success = all(isfinite, (rho, values.Z, Ares, Hres, Sres)) &&
              all(isfinite, lnphi) &&
              abs(calculated_pressure - pressure) <= max(2.0e-8 * pressure, 1.0e-6)
    return (
        rho_mol_m3 = rho,
        rho_kg_m3 = rho * sum(composition .* masses) / 1000.0,
        Z = values.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        Sres_TP_J_mol_K = Sres + R * log(values.Z),
        lnphi = lnphi,
        mu_res_over_RT = values.mu,
        P_calculated_Pa = calculated_pressure,
        eta = eta,
        density_roots_mol_m3 = roots ./ c.scale,
        converged = success,
        message = success ? "Converged" : "Pressure residual or property finiteness check failed",
    )
end

function _pure_parameters(p, i)
    return Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

function _saturation_difference(c, turning, logpressure)
    target = exp(logpressure)
    roots = _density_roots(c, target, turning)
    length(roots) >= 2 || return NaN
    vapor = _point(c, roots[1])
    liquid = _point(c, roots[end])
    (vapor.Z > 0.0 && liquid.Z > 0.0) || return NaN
    return (liquid.a + liquid.Z - 1.0 - log(liquid.Z)) -
           (vapor.a + vapor.Z - 1.0 - log(vapor.Z))
end

# Pure saturation is calculated from the EOS, not a compound correlation.
# This also supplies useful starting values for binary coexistence.
function _pure_saturation(T, p)
    c = _context(T, [1.0], p)
    turning = _turning_points(c)
    length(turning) >= 2 || return nothing
    for i in 1:(length(turning) - 1)
        lo_eta, hi_eta = turning[i], turning[i + 1]
        _mechanical(c, (lo_eta + hi_eta) / 2.0) < 0.0 || continue
        upper_pressure = _redpressure(c, lo_eta)
        lower_pressure = _redpressure(c, hi_eta)
        (upper_pressure > 0.0 && upper_pressure > lower_pressure) || continue
        width = upper_pressure - max(lower_pressure, 0.0)
        upper = upper_pressure - width * 1.0e-9
        lower = lower_pressure > 0.0 ?
                lower_pressure + width * 1.0e-9 :
                max(upper_pressure * 1.0e-80, 1.0e-290)
        (0.0 < lower < upper) || continue
        f = ell -> _saturation_difference(c, turning, ell)
        fl, fu = f(log(lower)), f(log(upper))
        (isfinite(fl) && isfinite(fu)) || continue
        signbit(fl) != signbit(fu) || continue
        ell = _bisect(f, log(lower), log(upper); ftol = 1.0e-11)
        ell === nothing && continue
        target = exp(ell)
        roots = _density_roots(c, target, turning)
        length(roots) >= 2 || continue
        eta_v, eta_l = roots[1], roots[end]
        eta_l > eta_v * (1.0 + 1.0e-5) || continue
        pressure = target * R * T / c.scale
        pressure_l = _redpressure(c, eta_l) * R * T / c.scale
        pressure_v = _redpressure(c, eta_v) * R * T / c.scale
        error = max(abs(pressure_l - pressure), abs(pressure_v - pressure))
        error <= max(pressure * 2.0e-7, 1.0e-6) || continue
        return (
            P_Pa = pressure,
            rho_liquid_mol_m3 = eta_l / c.scale,
            rho_vapor_mol_m3 = eta_v / c.scale,
        )
    end
    return nothing
end

function _failed_bubble(message)
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false,
        message = message,
    )
end

# Both fractions are formed explicitly to preserve a tiny minority fraction.
function _logistic_pair(value)
    if value >= 0.0
        t = exp(-value)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(value)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

# q = [log(rho_liquid), log(rho_vapor), log(y1/y2)].
# Chemical-potential equality uses the ideal number-density term directly,
# so intermediate iterates may cross negative-pressure regions without log(Z).
function _bubble_values(q, T, x, p, context_liquid)
    all(isfinite, q) || return nothing
    (abs(q[1]) < 650.0 && abs(q[2]) < 650.0 && abs(q[3]) < 650.0) ||
        return nothing
    rho_l, rho_v = exp(q[1]), exp(q[2])
    rho_l > rho_v * (1.0 + 1.0e-6) || return nothing
    y = _logistic_pair(q[3])
    all(v -> v > 0.0, y) || return nothing
    context_vapor = _context(T, y, p)
    eta_l = rho_l * context_liquid.scale
    eta_v = rho_v * context_vapor.scale
    (0.0 < eta_l < ETA_MAX && 0.0 < eta_v < ETA_MAX) || return nothing
    liquid = _thermo(T, rho_l, x, p)
    vapor = _thermo(T, rho_v, y, p)
    residual = [
        (rho_l / rho_v) * liquid.Z - vapor.Z,
        q[1] - q[2] + log(x[1]) - log(y[1]) + liquid.mu[1] - vapor.mu[1],
        q[1] - q[2] + log(x[2]) - log(y[2]) + liquid.mu[2] - vapor.mu[2],
    ]
    all(isfinite, residual) || return nothing
    return (
        residual = residual,
        rho_l = rho_l, rho_v = rho_v, y = y,
        liquid = liquid, vapor = vapor,
        eta_l = eta_l, eta_v = eta_v,
        context_vapor = context_vapor,
    )
end

function _newton_bubble(initial, T, x, p, context_liquid)
    q = copy(initial)
    current = _bubble_values(q, T, x, p, context_liquid)
    current === nothing && return nothing
    for iteration in 1:100
        residual = current.residual
        maximum(abs, residual) < 1.0e-9 && return current
        jacobian = zeros(3, 3)
        for j in 1:3
            h = 1.0e-5
            plus, minus = copy(q), copy(q)
            plus[j] += h
            minus[j] -= h
            vp = _bubble_values(plus, T, x, p, context_liquid)
            vm = _bubble_values(minus, T, x, p, context_liquid)
            if vp !== nothing && vm !== nothing
                jacobian[:, j] = (vp.residual .- vm.residual) ./ (2.0 * h)
            elseif vp !== nothing
                jacobian[:, j] = (vp.residual .- residual) ./ h
            elseif vm !== nothing
                jacobian[:, j] = (residual .- vm.residual) ./ h
            else
                return nothing
            end
        end
        step = try
            -(jacobian \ residual)
        catch error
            if error isa SingularException || error isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        limiter = max(1.0, abs(step[1]) / 0.5,
                      abs(step[2]) / 2.0, abs(step[3]) / 3.0)
        step ./= limiter
        merit = sum(abs2, residual)
        accepted = false
        fraction = 1.0
        for backtrack in 1:28
            trial_q = q .+ fraction .* step
            trial = _bubble_values(trial_q, T, x, p, context_liquid)
            if trial !== nothing &&
               (sum(abs2, trial.residual) < merit * (1.0 - 1.0e-4 * fraction) ||
                maximum(abs, trial.residual) < 1.0e-9)
                q = trial_q
                current = trial
                accepted = true
                break
            end
            fraction *= 0.5
        end
        if !accepted
            return maximum(abs, current.residual) < 2.0e-8 ? current : nothing
        end
    end
    return maximum(abs, current.residual) < 2.0e-8 ? current : nothing
end

function _accepted_bubble(solution, T, x, p, context_liquid, turning_liquid)
    solution === nothing && return nothing
    s = solution
    (s.liquid.Z > 0.0 && s.vapor.Z > 0.0) || return nothing
    s.rho_l > s.rho_v * (1.0 + 1.0e-5) || return nothing
    _mechanical(context_liquid, s.eta_l) > 0.0 || return nothing
    _mechanical(s.context_vapor, s.eta_v) > 0.0 || return nothing
    pl = s.rho_l * R * T * s.liquid.Z
    pv = s.rho_v * R * T * s.vapor.Z
    pressure = (pl + pv) / 2.0
    (isfinite(pressure) && pressure > 0.0) || return nothing
    abs(pl - pv) <= max(2.0e-7 * pressure, 1.0e-6) || return nothing
    maximum(abs, s.residual[2:3]) < 2.0e-8 || return nothing

    # Reject unstable and same-branch solutions, including the trivial
    # equal-density solution of the coexistence equations.
    roots_l = _density_roots(context_liquid,
                            pressure * context_liquid.scale / (R * T),
                            turning_liquid)
    roots_v = _density_roots(s.context_vapor,
                            pressure * s.context_vapor.scale / (R * T))
    (isempty(roots_l) || isempty(roots_v)) && return nothing
    abs(roots_l[end] - s.eta_l) <= 2.0e-5 * s.eta_l || return nothing
    abs(roots_v[1] - s.eta_v) <= 2.0e-5 * s.eta_v || return nothing
    return (
        P_Pa = pressure,
        y_vapor = s.y ./ sum(s.y),
        rho_liquid_mol_m3 = s.rho_l,
        rho_vapor_mol_m3 = s.rho_v,
        lnphi_liquid = s.liquid.mu .- log(s.liquid.Z),
        lnphi_vapor = s.vapor.mu .- log(s.vapor.Z),
        converged = true,
        message = "Distinct mechanically stable phases with equal pressure and fugacities",
    )
end

function _liquid_seed(c, turning, pressure, T)
    roots = _density_roots(c, pressure * c.scale / (R * T), turning)
    if !isempty(roots) && roots[end] > 0.08
        return roots[end] / c.scale
    end
    eta = isempty(turning) ? 0.45 : clamp(turning[end] + 0.10, 0.25, 0.62)
    return eta / c.scale
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate a binary isothermal bubble point by simultaneous equality of
pressure and both chemical potentials. Uses EOS pure saturation estimates,
bounded multistart Newton iteration, and final mechanical/branch checks.
A pure endpoint uses the corresponding pure-fluid saturation calculation.
Failure, including failure to find distinct phases, returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        sat = _pure_saturation(T, _pure_parameters(p, i))
        sat === nothing &&
            return _failed_bubble("No distinct pure-fluid saturation phases found")
        return (
            P_Pa = sat.P_Pa,
            y_vapor = copy(x),
            rho_liquid_mol_m3 = sat.rho_liquid_mol_m3,
            rho_vapor_mol_m3 = sat.rho_vapor_mol_m3,
            converged = true,
            message = "Pure endpoint saturation",
        )
    end

    c = _context(T, x, p)
    turning = _turning_points(c)
    initial_pressures = zeros(2)
    for i in 1:2
        pure = _pure_parameters(p, i)
        sat = _pure_saturation(T, pure)
        if sat !== nothing
            initial_pressures[i] = sat.P_Pa
        else
            # A dimensional seed only, never a returned thermodynamic result.
            # It provides a finite starting pressure for supercritical species.
            ci = _context(T, [1.0], pure)
            trial_tc = p.epsilon[i] * (0.8 + 0.5 * p.m[i])
            exponent = clamp(5.0 * (1.0 - trial_tc / T), -60.0, 15.0)
            initial_pressures[i] = (R * T / ci.scale) * 0.03 * exp(exponent)
        end
    end
    base_pressure = sum(x .* initial_pressures)
    if !(isfinite(base_pressure) && base_pressure > 0.0)
        return _failed_bubble("Unable to construct finite coexistence starting values")
    end
    y0 = x .* initial_pressures
    y0 ./= sum(y0)
    initial_logit = log(y0[1]) - log(y0[2])
    composition_seeds = (
        initial_logit,
        log(x[1]) - log(x[2]),
        log(0.01 / 0.99),
        log(0.99 / 0.01),
        0.0,
    )
    for logit in composition_seeds
        y = _logistic_pair(logit)
        cv = _context(T, y, p)
        for multiplier in (1.0, 0.2, 5.0, 0.02, 20.0)
            pressure = base_pressure * multiplier
            rho_l = _liquid_seed(c, turning, pressure, T)
            rho_v = min(pressure / (R * T), 0.06 / cv.scale, 0.2 * rho_l)
            rho_v > 0.0 || continue
            initial = [log(rho_l), log(rho_v), logit]
            solution = _newton_bubble(initial, T, x, p, c)
            result = _accepted_bubble(solution, T, x, p, c, turning)
            result !== nothing && return result
        end
    end

    # Additional dense-phase starts help when the liquid-composition isotherm
    # has only a vapor root at the initial pressure.
    cv = _context(T, y0, p)
    for eta_l in (0.30, 0.50, 0.62)
        rho_l = eta_l / c.scale
        rho_v = min(base_pressure / (R * T), 0.03 / cv.scale, 0.1 * rho_l)
        initial = [log(rho_l), log(rho_v), initial_logit]
        solution = _newton_bubble(initial, T, x, p, c)
        result = _accepted_bubble(solution, T, x, p, c, turning)
        result !== nothing && return result
    end
    return _failed_bubble(
        "No verified distinct vapor-liquid coexistence solution found; " *
        "the state may be outside the two-phase region or iteration may have failed",
    )
end