# Isothermal coexistence at fixed liquid composition.
#
# q = log(b_L*rho_L), v = log(b_L*rho_V)
# h = log(y1/y2) - log(x1/x2)
#
# The density scale b_L is fixed throughout a solve. Using Helmholtz
# derivatives in these coordinates avoids evaluating log(Z_L) during
# intermediate Newton steps at negative liquid pressure.

@inline function _vapor_fractions(x, h)
    if x[1] == 0.0 || x[2] == 0.0
        return (x, 0.0)
    end
    l1 = log(x[1]) + h
    l2 = log(x[2])
    shift = max(l1, l2)
    w1 = exp(l1 - shift)
    w2 = exp(l2 - shift)
    denom = w1 + w2
    y1 = w1 / denom
    y2 = w2 / denom
    lognorm = abs(h) < 0.5 ? log1p(x[1] * expm1(h)) :
              shift + log(denom)
    kl = y1 * h - lognorm
    ((y1, y2), kl)
end

function _phase_data(T, x, f, p, eta)
    s = _mechanical(p, eta)
    d = _composition_derivatives(T, x, f, p, eta)
    (a = s.a, Z = s.Z, slope = s.slope,
     ax = d.ax, axx = d.axx, cross = d.cross)
end

# Three equations enforce pressure equality, the common tangent
# condition, and equality of the chemical-potential difference.
# F2 is the vapor-weighted chemical-potential difference plus F1.
function _bubble_equations(T, x, f, pl, q, v, h)
    all(isfinite, (q, v, h)) || return nothing
    gap = q - v
    (1.0e-6 < gap < 700.0 && -700.0 < q <= log(MAX_ETA)) ||
        return nothing

    eL = exp(q)
    r = exp(-gap)
    separation = -expm1(-gap)
    y, kl = _vapor_fractions(x, h)
    pv = _mixture(T, y, f)
    eV = exp(v) * pv.b / pl.b
    (0.0 < eV <= MAX_ETA) || return nothing

    L = _phase_data(T, x, f, pl, eL)
    V = _phase_data(T, y, f, pv, eV)
    delta = y[1] * x[2] - y[2] * x[1]
    dy = y[1] * y[2]
    endpoint = x[1] == 0.0 || x[2] == 0.0

    F1 = L.Z - r * V.Z
    F2 = -gap + kl + V.a - L.a - delta * L.ax + separation * V.Z
    F3 = endpoint ? h : h + V.ax - L.ax

    # Divide out the coalescing-density solution to discourage
    # convergence to the trivial identical-phase family.
    s = separation
    residual = (F1 / s, F2 / (s * s), F3 / s)
    all(isfinite, residual) || return nothing

    # Analytic Jacobian with rows scaled by the same factors as the
    # residual. cross = rho*d(a_x)/d(rho) = dZ/dx.
    scale = r / s
    j11 = (L.slope - F1 - scale * F1) / s
    j12 = (-r * V.slope + scale * F1) / s
    j13 = -r * dy * V.cross / s

    j21 = (-F1 - delta * L.cross - 2.0 * scale * F2) / (s * s)
    j22 = (s * V.slope + 2.0 * scale * F2) / (s * s)
    j23 = dy * (F3 + s * V.cross) / (s * s)

    if endpoint
        j31 = -scale * F3 / s
        j32 = scale * F3 / s
        j33 = 1.0 / s
    else
        j31 = (-L.cross - scale * F3) / s
        j32 = (V.cross + scale * F3) / s
        j33 = (1.0 + dy * V.axx) / s
    end
    jacobian = ((j11, j12, j13),
                (j21, j22, j23),
                (j31, j32, j33))
    merit = _square(residual[1]) + _square(residual[2]) +
            _square(residual[3])
    isfinite(merit) || return nothing

    (residual = residual, jacobian = jacobian, merit = merit,
     raw = (F1, F2, F3), L = L, V = V, y = y, pv = pv,
     eL = eL, eV = eV, ratio = r)
end

@inline function _cross3(a, b)
    (a[2] * b[3] - a[3] * b[2],
     a[3] * b[1] - a[1] * b[3],
     a[1] * b[2] - a[2] * b[1])
end

@inline _dot3(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]

# Solve a 3 by 3 system from its rows. Row normalization keeps the
# determinant test meaningful across different pressure scales.
function _newton_step(J, residual)
    scales = ntuple(i -> maximum(abs, J[i]), 3)
    all(z -> isfinite(z) && z > 0.0, scales) || return nothing
    rows = ntuple(i -> ntuple(j -> J[i][j] / scales[i], 3), 3)
    rhs = ntuple(i -> -residual[i] / scales[i], 3)
    a, b, c = rows
    bc = _cross3(b, c)
    ca = _cross3(c, a)
    ab = _cross3(a, b)
    det = _dot3(a, bc)
    isfinite(det) && abs(det) > 1.0e-15 || return nothing
    step = ntuple(i -> (rhs[1] * bc[i] + rhs[2] * ca[i] +
                        rhs[3] * ab[i]) / det, 3)
    all(isfinite, step) ? step : nothing
end

@inline function _locally_stable(s, x)
    s.slope > 0.0 || return false
    fraction_product = x[1] * x[2]
    fraction_product == 0.0 && return true
    s.slope * (1.0 + fraction_product * s.axx) -
        fraction_product * s.cross * s.cross > 0.0
end

function _bubble_result(T, x, pl, result, liquid_turns)
    L, V = result.L, result.V
    y = result.y
    _locally_stable(L, x) && _locally_stable(V, y) || return nothing
    V.Z > 0.0 || return nothing
    result.ratio < 1.0 - 1.0e-5 || return nothing
    rhoL = result.eL / pl.b
    rhoV = result.eV / result.pv.b
    P = R * T * rhoV * V.Z
    all(isfinite, (P, rhoL, rhoV)) && P > 0.0 && rhoL > rhoV > 0.0 ||
        return nothing

    # Verify that the two roots match the requested outer branches.
    targetL = P * pl.b / (R * T)
    targetV = P * result.pv.b / (R * T)
    rootsL = _density_roots(pl, targetL, liquid_turns)
    rootsV = _density_roots(result.pv, targetV)
    abs(last(rootsL) - result.eL) <= 2.0e-7 * result.eL ||
        return nothing
    abs(first(rootsV) - result.eV) <= 2.0e-7 * result.eV ||
        return nothing

    (P_Pa = P,
     y_vapor = [y[1], y[2]],
     rho_liquid_mol_m3 = rhoL,
     rho_vapor_mol_m3 = rhoV,
     converged = true)
end

function _bubble_newton(T, x, f, pl, liquid_turns, seed)
    q, v, h = seed
    current = _bubble_equations(T, x, f, pl, q, v, h)
    current === nothing && return nothing

    for iteration in 1:90
        pressure_error = abs(current.raw[1])
        pressure_tolerance = max(5.0e-14 * max(1.0, abs(current.L.slope)),
                                 2.0e-11 * current.ratio * abs(current.V.Z))
        if current.merit < 1.0e-20 && pressure_error <= pressure_tolerance
            return _bubble_result(T, x, pl, current, liquid_turns)
        end

        step = _newton_step(current.jacobian, current.residual)
        step === nothing && return nothing
        length_scale = max(1.0, abs(step[1]) / 0.35,
                           abs(step[2]) / 2.5, abs(step[3]) / 5.0)
        damping = inv(length_scale)
        accepted = false
        for backtrack in 1:26
            nq = q + damping * step[1]
            nv = v + damping * step[2]
            nh = h + damping * step[3]
            trial = _bubble_equations(T, x, f, pl, nq, nv, nh)
            if trial !== nothing &&
               trial.merit < current.merit * (1.0 - 1.0e-4 * damping)
                q, v, h = nq, nv, nh
                current = trial
                accepted = true
                break
            end
            damping *= 0.5
        end
        accepted || return nothing
    end
    nothing
end

# At zero vapor density the residual vapor chemical potentials vanish.
# This provides a parameter-based starting estimate even when a pure
# component is supercritical and has no saturation pressure.
function _ideal_seed(T, x, f, pl, eta)
    L = _phase_data(T, x, f, pl, eta)
    q = log(eta)
    if x[1] == 0.0 || x[2] == 0.0
        h = 0.0
        logr = L.a + L.Z - 1.0
    else
        h = L.ax
        z1 = log(x[1]) + x[2] * L.ax
        z2 = log(x[2]) - x[1] * L.ax
        zmax = max(z1, z2)
        logr = L.a + L.Z - 1.0 + zmax +
               log(exp(z1 - zmax) + exp(z2 - zmax))
    end
    (q, q + clamp(logr, -650.0, log(0.55)), h)
end

# Improve the vapor composition at an estimated density ratio while
# holding the liquid state fixed.
function _ratio_seed(T, x, f, pl, eta, ratio)
    q = log(eta)
    v = q + log(ratio)
    if x[1] == 0.0 || x[2] == 0.0
        return (q, v, 0.0)
    end
    L = _phase_data(T, x, f, pl, eta)
    h = L.ax * (1.0 - ratio)
    for iteration in 1:10
        y, _ = _vapor_fractions(x, h)
        pv = _mixture(T, y, f)
        eV = eta * ratio * pv.b / pl.b
        0.0 < eV < MAX_ETA || break
        V = _phase_data(T, y, f, pv, eV)
        residual = h + V.ax - L.ax
        derivative = 1.0 + y[1] * y[2] * V.axx
        isfinite(residual) && isfinite(derivative) || break
        abs(residual) < 1.0e-7 && break
        if derivative > 0.05
            h -= clamp(residual / derivative, -3.0, 3.0)
        else
            h -= clamp(0.5 * residual, -2.0, 2.0)
        end
    end
    (q, v, h)
end

function _liquid_guesses(pl, turns)
    guesses = Float64[]
    lo = isempty(turns) ? 0.0 : last(turns)
    hi = MAX_ETA
    lower_pressure = _reduced_pressure(pl, lo)
    upper_pressure = _reduced_pressure(pl, hi)

    if lo > 0.0 && lower_pressure <= 0.0 < upper_pressure
        push!(guesses, _increasing_root(pl, 0.0, lo, hi))
    end

    # Reduced pressure guesses span dilute-vapor through dense-vapor
    # conditions without requiring critical-property correlations.
    for target in (0.003, 0.015, 0.04, 0.09, 0.18)
        if lower_pressure < target < upper_pressure
            e = _increasing_root(pl, target, lo, hi)
            e > 0.035 && push!(guesses, e)
        end
    end
    if lo > 0.0
        push!(guesses, min(0.98 * MAX_ETA, lo + 0.025))
    end
    append!(guesses, (0.33, 0.25, 0.19, 0.13, 0.42, 0.50, 0.09))

    filtered = Float64[]
    for e in guesses
        if 0.0 < e < MAX_ETA && _slope(pl, e) > 0.0 &&
           all(v -> abs(v - e) > 5.0e-5, filtered)
            push!(filtered, e)
        end
    end
    filtered
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid coexistence for a prescribed
liquid composition. Returns pressure, vapor composition and both molar
densities. Binary composition endpoints give pure-fluid coexistence.
A failed search raises an error instead of returning an identical-phase
solution as a bubble point.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    f = _fluid(m, sigma_A, epsilon_K, kij)
    f.n == 2 || throw(DimensionMismatch("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    _positive_pair(molar_mass_g_mol, 2, "molar_mass_g_mol")
    pl = _checked_mixture(T, x, f)
    turns = _spinodals(pl)
    guesses = _liquid_guesses(pl, turns)

    if (x[1] == 0.0 || x[2] == 0.0) && length(turns) < 2
        error("no distinct pure-component vapor and liquid branches at this temperature")
    end

    for eta in guesses
        seed = _ideal_seed(T, x, f, pl, eta)
        result = _bubble_newton(T, x, f, pl, turns, seed)
        result === nothing || return result
    end

    for ratio in (0.08, 0.30, 0.58, 0.78, 0.015, 0.90, 0.002)
        for eta in guesses
            seed = _ratio_seed(T, x, f, pl, eta, ratio)
            result = _bubble_newton(T, x, f, pl, turns, seed)
            result === nothing || return result
        end
    end

    error("bubble-point search failed to find distinct, locally stable coexisting phases")
end