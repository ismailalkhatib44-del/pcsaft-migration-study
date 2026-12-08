# Binary liquid-vapor equilibrium. Pressure is scaled by RT throughout
# the nonlinear solver. All external pressures are in Pa.

function _bubble_failure()
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false)
end

function _bubble_result(T, pressure, y, nl, nv)
    return (P_Pa=pressure * R * T, y_vapor=copy(y),
            rho_liquid_mol_m3=nl, rho_vapor_mol_m3=nv,
            converged=true)
end

# Pure endpoints of a binary isotherm are ordinary saturation calculations.
function _endpoint_bubble(T, x, q, branches)
    length(branches) >= 2 || return _bubble_failure()
    liquid = last(branches)
    vapor = first(branches)
    lower = max(0.0, liquid.pmin, vapor.pmin)
    upper = min(liquid.pmax, vapor.pmax)
    upper > lower || return _bubble_failure()

    function difference(p)
        nl = _density_on_branch(q, liquid, p)
        nv = _density_on_branch(q, vapor, p)
        al = _helmholtz(q, q.pack * nl)
        av = _helmholtz(q, q.pack * nv)
        return al - av + p / nl - p / nv + log(nl / nv)
    end

    fhi = difference(upper)
    fhi <= 0.0 || return _bubble_failure()
    if lower == 0.0
        lower = upper * 0.1
        for iteration in 1:140
            difference(lower) >= 0.0 && break
            lower *= 0.1
        end
    end
    lower > 0.0 || return _bubble_failure()
    difference(lower) >= 0.0 || return _bubble_failure()

    # Geometric bisection retains accuracy for low saturation pressures.
    lo = log(lower)
    hi = log(upper)
    for iteration in 1:100
        mid = 0.5 * (lo + hi)
        (mid == lo || mid == hi) && break
        p = clamp(exp(mid), lower, upper)
        if difference(p) > 0.0
            lo = mid
        else
            hi = mid
        end
    end
    p = clamp(exp(0.5 * (lo + hi)), lower, upper)
    nl = _density_on_branch(q, liquid, p)
    nv = _density_on_branch(q, vapor, p)
    if nl > nv * (1.0 + 1.0e-7) && abs(difference(p)) < 1.0e-8
        return _bubble_result(T, p, x, nl, nv)
    end
    return _bubble_failure()
end

# Stable logistic transformation, retaining trace concentrations in both
# components without subtracting a number close to one from one.
function _vapor_fractions(s)
    if s >= 0.0
        v = exp(-s)
        return [1.0 / (1.0 + v), v / (1.0 + v)]
    else
        v = exp(s)
        return [v / (1.0 + v), 1.0 / (1.0 + v)]
    end
end

# Unknowns are log vapor density and log(y1/y2). Vapor pressure determines
# liquid density on the dense branch, enforcing pressure equality at each
# feasible iteration. The two residuals are logarithmic fugacity ratios.
function _bubble_trial(T, x, params, ql, liquid, w, s)
    isfinite(w) && isfinite(s) && abs(s) < 700.0 || return nothing
    nv = exp(w)
    isfinite(nv) && nv > 0.0 || return nothing
    y = _vapor_fractions(s)
    qv = _isotherm(T, y, params)
    tv = qv.pack * nv
    0.0 < tv < ETA_MAX || return nothing

    zv = _compressibility(qv, tv)
    isfinite(zv) && zv > 0.0 || return nothing
    _slope(qv, tv) > 0.0 || return nothing

    pressure = nv * zv
    max(0.0, liquid.pmin) < pressure < liquid.pmax || return nothing
    nl = _density_on_branch(ql, liquid, pressure)
    gap = log(nl / nv)
    gap > 1.0e-7 || return nothing

    zl = pressure / nl
    _, mul = _chemical(T, nl, x, params, ql, zl)
    _, muv = _chemical(T, nv, y, params, qv, zv)

    # ln(f_i/RT) = ln(rho) + ln(x_i) + mu_i^res/(RT).
    r1 = -gap + log(y[1]) - log(x[1]) + muv[1] - mul[1]
    r2 = -gap + log(y[2]) - log(x[2]) + muv[2] - mul[2]
    isfinite(r1) && isfinite(r2) || return nothing

    # Penalize collapse to the continuum of identical-phase solutions.
    merit = max(abs(r1), abs(r2)) / min(1.0, gap)
    return (r1=r1, r2=r2, merit=merit, pressure=pressure,
            nl=nl, nv=nv, y=y, qv=qv, tv=tv)
end

# Use central differences where feasible and one-sided differences
# close to a limit of mechanical stability.
function _bubble_column(trial, base, w, s, dw, ds)
    h = 1.0e-5
    for iteration in 1:7
        plus = trial(w + h * dw, s + h * ds)
        minus = trial(w - h * dw, s - h * ds)
        if plus !== nothing && minus !== nothing
            return ((plus.r1 - minus.r1) / (2.0 * h),
                    (plus.r2 - minus.r2) / (2.0 * h))
        elseif plus !== nothing
            return ((plus.r1 - base.r1) / h,
                    (plus.r2 - base.r2) / h)
        elseif minus !== nothing
            return ((base.r1 - minus.r1) / h,
                    (base.r2 - minus.r2) / h)
        end
        h *= 0.1
    end
    return nothing
end

function _bubble_newton(trial, w, s)
    current = trial(w, s)
    current === nothing && return nothing

    for iteration in 1:70
        if current.merit < 2.0e-10
            # Check that the solution is on the lowest-density vapor branch.
            vapor = first(_branches(current.qv))
            if current.tv <= vapor.hi * (1.0 + 1.0e-10)
                return current
            end
            return nothing
        end

        col1 = _bubble_column(trial, current, w, s, 1.0, 0.0)
        col2 = _bubble_column(trial, current, w, s, 0.0, 1.0)
        (col1 === nothing || col2 === nothing) && return nothing

        a, c = col1
        b, d = col2
        determinant = a * d - b * c
        scale = max(abs(a * d), abs(b * c), 1.0e-30)
        isfinite(determinant) && abs(determinant) > 1.0e-13 * scale ||
            return nothing

        dw = (b * current.r2 - d * current.r1) / determinant
        ds = (c * current.r1 - a * current.r2) / determinant
        isfinite(dw) && isfinite(ds) || return nothing

        # Damping bounds the multiplicative changes of density and composition.
        step = 1.0 / max(1.0, abs(dw) / 2.0, abs(ds) / 3.0)
        accepted = false
        for backtrack in 1:28
            wn = w + step * dw
            sn = s + step * ds
            candidate = trial(wn, sn)
            if candidate !== nothing &&
               candidate.merit < current.merit * (1.0 - 1.0e-4 * step)
                w = wn
                s = sn
                current = candidate
                accepted = true
                break
            end
            step *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Find a binary isothermal bubble point by equating the two component
fugacities in distinct liquid and vapor roots. Pure composition endpoints
are supported. An unresolved equilibrium returns `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, params = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _positive_vector(molar_mass_g_mol, 2, "molar_mass_g_mol")

    ql = _isotherm(T, x, params)
    branches = _branches(ql)
    if iszero(x[1]) || iszero(x[2])
        return _endpoint_bubble(T, x, ql, branches)
    end

    liquid = last(branches)
    low = max(0.0, liquid.pmin)
    liquid.pmax > low || return _bubble_failure()

    # Estimate incipient vapor composition from liquid fugacities.
    # A liquid branch that starts at zero density needs a finite-pressure
    # reference state to provide a useful initial composition.
    reference_increment = liquid.lo > 0.0 ? 1.0e-7 : 0.045
    pref = low + min(reference_increment / ql.pack,
                     0.25 * (liquid.pmax - low))
    pref > low || return _bubble_failure()
    nlref = _density_on_branch(ql, liquid, pref)
    _, mul = _chemical(T, nlref, x, params, ql, pref / nlref)
    l1 = log(x[1]) + mul[1]
    l2 = log(x[2]) + mul[2]
    s0 = l1 - l2
    sx = log(x[1]) - log(x[2])
    peak = max(l1, l2)
    logideal = log(nlref) + peak + log(exp(l1 - peak) + exp(l2 - peak))
    ideal = exp(clamp(logideal, -650.0, 650.0))
    isfinite(s0) || return _bubble_failure()

    trial = (w, s) -> _bubble_trial(T, x, params, ql, liquid, w, s)

    # Multiple physically generated starts accommodate unequal volatilities,
    # supercritical constituents and mixtures close to a critical point.
    starts = (s0, 0.5 * (sx + s0), s0 + 0.8, s0 - 0.8,
              sx + 2.5, sx - 2.5, sx + 5.0, sx - 5.0,
              s0 + 2.0, s0 - 2.0, sx)
    for seed in starts
        s = clamp(seed, -650.0, 650.0)
        y = _vapor_fractions(s)
        qv = _isotherm(T, y, params)
        vapor = first(_branches(qv))
        ceiling = min(liquid.pmax, vapor.pmax)
        ceiling > low || continue
        high = min(ceiling, low + 0.30 / ql.pack)
        width = high - low
        width > 0.0 || continue

        guess = if ideal <= low
            low + 0.20 * width
        elseif ideal >= high
            low + 0.75 * width
        else
            ideal
        end

        for pseed in (guess, low + 0.50 * width,
                      low + 0.12 * width, low + 0.90 * width,
                      low + 0.025 * width)
            low < pseed < ceiling || continue
            nv = _density_on_branch(qv, vapor, pseed)
            solution = _bubble_newton(trial, log(nv), s)
            if solution !== nothing
                return _bubble_result(T, solution.pressure, solution.y,
                                      solution.nl, solution.nv)
            end
        end
    end
    return _bubble_failure()
end