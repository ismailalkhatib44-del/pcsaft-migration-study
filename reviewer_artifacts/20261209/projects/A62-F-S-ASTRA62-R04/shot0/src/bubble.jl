# Binary isothermal vapor-liquid equilibrium.
#
# Unknowns are log liquid density, log vapor density, and the change
# in the composition log odds between the two phases. Chemical potentials
# are evaluated in density variables, avoiding logarithms of trial
# liquid pressures during the nonlinear iteration.

function _vapor_composition(x, l)
    if x[1] == 0.0 || x[2] == 0.0
        return x, 0.0
    end
    shift = max(0.0, l)
    a = x[1] * exp(l - shift)
    b = x[2] * exp(-shift)
    s = a + b
    return (a / s, b / s), shift + log(s)
end

function _phase_data(T, rho, x, c, p)
    e = rho * p.b
    (isfinite(e) && 0 < e < MAXETA) || return nothing
    z = 1 + _zres(p, e)
    slope = _slope(p, e)
    (isfinite(z) && isfinite(slope) && slope > 0) || return nothing
    a = _helm(p, e)
    dx, zx = _composition_derivatives(T, rho, x, c)
    all(isfinite, (a, dx, zx)) || return nothing
    return (rho=rho, eta=e, z=z, slope=slope, a=a, dx=dx, zx=zx)
end

# Differentiate the complex-step composition derivative for the
# curvature used in the Newton Jacobian. The small signed extension
# beyond a pure endpoint only evaluates the analytic Helmholtz function.
function _curvature(T, rho, y, c)
    mb = y[1] * c.m[1] + y[2] * c.m[2]
    scale = min(1.0, mb / maximum(c.m))
    h = 1.0e-5 * scale
    yp = (y[1] + h, y[2] - h)
    ym = (y[1] - h, y[2] + h)
    ap, _ = _composition_derivatives(T, rho, yp, c)
    am, _ = _composition_derivatives(T, rho, ym, c)
    return (ap - am) / (2 * h)
end

function _bubble_residual(T, x, c, pl, rl, rv, l)
    if !(isfinite(rl) && isfinite(rv) && isfinite(l) &&
         rl > rv > 0 && rv / rl < 1 - 1.0e-8 && abs(l) < 700)
        return nothing
    end
    y, lognorm = _vapor_composition(x, l)
    pv = _mix(T, y, c)
    liquid = _phase_data(T, rl, x, c, pl)
    liquid === nothing && return nothing
    vapor = _phase_data(T, rv, y, c, pv)
    vapor === nothing && return nothing
    vapor.z > 0 || return nothing
    ratio = rv / rl
    pressure_error = liquid.z - ratio * vapor.z
    base = log(rl / rv) + (liquid.a - vapor.a) +
           (liquid.z - vapor.z)
    endpoint = x[1] == 0.0 || x[2] == 0.0
    if endpoint
        weighted = base
        difference = 0.0
    else
        weighted = base + lognorm - y[1] * l +
                   (y[1] - x[1]) * liquid.dx
        difference = liquid.dx - vapor.dx - l
    end
    merit = max(abs(weighted), abs(difference), 3 * abs(pressure_error))
    isfinite(merit) || return nothing
    return (liquid=liquid, vapor=vapor, y=y, pv=pv, ratio=ratio,
            E=pressure_error, W=weighted, D=difference, merit=merit,
            endpoint=endpoint)
end

# Eliminate the pressure differential using the vapor-composition
# weighted sum of chemical-potential differentials (Gibbs-Duhem).
function _bubble_step(T, x, c, f)
    L, V = f.liquid, f.vapor
    y = f.y
    r = f.ratio
    sl = L.slope + (y[1] - x[1]) * L.zx
    denom = L.slope - r * sl
    abs(denom) > 1.0e-14 || return nothing
    dl = (r * f.W - f.E) / denom
    u = f.W + sl * dl
    if f.endpoint
        dv = u / V.slope
        dy = 0.0
    else
        yy = y[1] * y[2]
        axx = _curvature(T, V.rho, y, c)
        g = 1 + yy * axx
        det = V.slope * g - yy * V.zx^2
        abs(det) > 1.0e-14 || return nothing
        v = f.D + L.zx * dl
        dv = (u * g - yy * V.zx * v) / det
        dy = (V.slope * v - V.zx * u) / det
    end
    all(isfinite, (dl, dv, dy)) || return nothing
    return dl, dv, dy
end

function _locally_stable(T, z, c, data)
    yprod = z[1] * z[2]
    yprod == 0.0 && return true
    axx = _curvature(T, data.rho, z, c)
    return 1 + yprod * (axx - data.zx^2 / data.slope) > 0
end

function _bubble_result(T, x, c, pl, intervals, f)
    L, V = f.liquid, f.vapor
    if f.ratio > 1 - 1.0e-5 || L.z <= 0
        return nothing
    end
    pressure = R * T * V.rho * V.z
    (isfinite(pressure) && pressure > 0) || return nothing
    # Reject coalesced roots and solutions on intermediate density
    # branches, and verify local composition stability of both phases.
    _locally_stable(T, x, c, L) || return nothing
    _locally_stable(T, f.y, c, V) || return nothing
    target_l = pressure * pl.b / (R * T)
    target_v = pressure * f.pv.b / (R * T)
    el = _root(pl, target_l, last(intervals))
    el === nothing && return nothing
    ev = _root(f.pv, target_v, first(_branches(f.pv)))
    ev === nothing && return nothing
    abs(el - L.eta) <= 2.0e-7 * L.eta || return nothing
    abs(ev - V.eta) <= 2.0e-7 * V.eta || return nothing
    return (P_Pa=pressure, y_vapor=[f.y[1], f.y[2]],
            rho_liquid_mol_m3=L.rho, rho_vapor_mol_m3=V.rho,
            converged=true)
end

function _bubble_newton(T, x, c, pl, intervals, rl, rv, l)
    f = _bubble_residual(T, x, c, pl, rl, rv, l)
    f === nothing && return nothing
    for iteration in 1:65
        delta = _bubble_step(T, x, c, f)
        delta === nothing && return nothing
        dl, dv, dy = delta
        if abs(f.W) < 2.0e-10 && abs(f.D) < 2.0e-10 &&
           abs(f.E) < max(8.0e-14, 2.0e-11 * f.ratio * f.vapor.z) &&
           abs(f.E) <= 2.0e-5 * f.ratio * f.vapor.z &&
           max(abs(dl), abs(dv), abs(dy)) < 2.0e-7
            return _bubble_result(T, x, c, pl, intervals, f)
        end
        alpha = min(1.0, 0.22 / max(abs(dl), 1.0e-30),
                    1.5 / max(abs(dv), 1.0e-30),
                    4.0 / max(abs(dy), 1.0e-30))
        accepted = false
        for backtrack in 1:24
            rln = rl * exp(alpha * dl)
            rvn = rv * exp(alpha * dv)
            ln = l + alpha * dy
            trial = _bubble_residual(T, x, c, pl, rln, rvn, ln)
            if trial !== nothing &&
               trial.merit < f.merit * (1 - 1.0e-4 * alpha)
                rl, rv, l = rln, rvn, ln
                f = trial
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

# Find a mechanically admissible vapor starting density, moving toward
# the ideal-gas limit when a trial lies in the unstable region.
function _bubble_seed(T, x, c, pl, intervals, rl, ratio, l)
    isfinite(l) && isfinite(ratio) || return nothing
    l = clamp(l, -600.0, 600.0)
    y, _ = _vapor_composition(x, l)
    pv = _mix(T, y, c)
    rv = min(rl * clamp(ratio, 1.0e-18, 0.92), 0.22 / pv.b)
    for j in 1:25
        ev = rv * pv.b
        if _slope(pv, ev) > 0 && 1 + _zres(pv, ev) > 0
            return _bubble_newton(T, x, c, pl, intervals, rl, rv, l)
        end
        rv *= 0.6
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate a binary isothermal bubble point from equality of pressure
and component fugacities. A pure endpoint represents saturation of
the present component. Failure to find distinct stable branches is
reported with converged=false and NaN properties.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, c = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(DimensionMismatch("bubble_point requires two components"))
    _vector(molar_mass_g_mol, 2, "molar mass")
    pl = _mix(T, x, c)
    intervals = _branches(pl)
    dense = last(intervals)
    lower = _pred(pl, dense[1])
    upper = _pred(pl, dense[2])
    endpoint = x[1] == 0.0 || x[2] == 0.0

    # Use a low-pressure liquid when it exists. Additional reduced
    # pressures provide starts for mixtures containing a supercritical
    # component, including liquids with positive spinodal pressure.
    targets = Float64[max(1.0e-10, lower + 1.0e-5)]
    append!(targets, [0.001, 0.004, 0.010, 0.020, 0.032, 0.048,
                      0.070, 0.100, 0.145, 0.210, 0.310, 0.480,
                      0.750, 1.150, 1.800])
    if lower > 0
        append!(targets, [lower + 0.001, lower + 0.01,
                          lower + 0.05, lower + 0.2])
    end

    # First try the ideal-vapor estimate obtained from the residual
    # chemical potentials of the candidate liquid.
    seeds = Tuple{Float64,Float64,Float64,Float64}[]
    for target in targets
        lower < target < upper || continue
        el = _root(pl, target, dense)
        el === nothing && continue
        el > 0.004 || continue
        rl = el / pl.b
        L = _phase_data(T, rl, x, c, pl)
        L === nothing && continue
        l0 = endpoint ? 0.0 : L.dx
        _, lognorm = _vapor_composition(x, l0)
        logratio = L.a + L.z - 1 + lognorm
        idealratio = exp(clamp(logratio, -40.0, 0.0))
        pratio = clamp(L.z / 0.8, 1.0e-12, 0.85)
        push!(seeds, (rl, idealratio, pratio, l0))
        result = _bubble_seed(T, x, c, pl, intervals, rl, idealratio, l0)
        result !== nothing && return result
        result = _bubble_seed(T, x, c, pl, intervals, rl, pratio, l0)
        result !== nothing && return result
    end

    # Composition and density restarts help when vapor nonideality
    # substantially changes the initial relative volatility.
    for (rl, idealratio, pratio, l0) in seeds
        guesses = endpoint ? (0.0,) :
                  (0.5 * l0, 1.4 * l0, 0.0, 2.0, -2.0, 5.0, -5.0)
        for l in guesses
            for ratio in (pratio, 0.08, 0.35, 0.70)
                result = _bubble_seed(T, x, c, pl, intervals, rl, ratio, l)
                result !== nothing && return result
            end
        end
    end
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false)
end