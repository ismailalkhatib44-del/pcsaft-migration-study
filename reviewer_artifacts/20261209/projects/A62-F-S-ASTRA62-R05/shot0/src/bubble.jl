# Binary isothermal coexistence in log liquid density, log vapor density,
# and vapor log mole ratio. The pressure is calculated from the vapor.
# Chemical potentials are expressed in density variables to avoid taking
# log(Z) for trial liquids that have negative calculated pressure.

@inline function _fractions(q)
    if q >= 0.0
        r = exp(-q)
        return (1.0 / (1.0 + r), r / (1.0 + r))
    else
        r = exp(q)
        return (r / (1.0 + r), 1.0 / (1.0 + r))
    end
end

@inline function _logadd(a, b)
    t = max(a, b)
    return t + log1p(exp(min(a, b) - t))
end

function _phase_data(f, T, x, rho, active)
    s = _mix(f, T, x)
    e = s.scale * rho
    0.0 < e < ETA_MAX || return nothing
    z, K = _zk(s, e)
    a = _alpha(s, e)
    ax, zx = active ? _axzx(f, T, x, rho) : (0.0, 0.0)
    all(isfinite, (z, K, a, ax, zx)) || return nothing
    return (; s, e, rho, z, K, a, ax, zx)
end

# A centered derivative of the complex-step composition gradient is
# needed only in the Newton Jacobian and the stability check.
function _curvature(f, T, p)
    x = p.s.x
    d = p.s.d
    m3max = max(f.m[1] * d[1]^3, f.m[2] * d[2]^3)
    step = 1.0e-5 * min(1.0, p.s.mb / max(f.m[1], f.m[2]),
                        (1.0 - p.e) * p.s.M3 / m3max)
    step > 0.0 || return NaN
    xp = (x[1] + step, x[2] - step)
    xm = (x[1] - step, x[2] + step)
    ap, _ = _axzx(f, T, xp, p.rho)
    am, _ = _axzx(f, T, xm, p.rho)
    return (ap - am) / (2.0 * step)
end

function _pair_data(f, T, x, qx, active, u, v, q)
    isfinite(u) && isfinite(v) && isfinite(q) || return nothing
    u > v + 1.0e-8 || return nothing
    -700.0 < v < u < 700.0 || return nothing
    abs(q) < 700.0 || return nothing
    y = active ? _fractions(q) : x
    L = _phase_data(f, T, x, exp(u), active)
    L === nothing && return nothing
    V = _phase_data(f, T, y, exp(v), active)
    V === nothing && return nothing
    V.z > 0.0 || return nothing

    r = exp(v - u)
    delta = x[1] <= 0.5 ? y[1] - x[1] : x[2] - y[2]
    entropy_mix = active ?
        y[1] * (log(y[1]) - log(x[1])) +
        y[2] * (log(y[2]) - log(x[2])) : 0.0

    # g is the pressure difference divided by rhoL*RT.
    # h is the vapor-weighted difference of dimensionless chemical potentials.
    # G is the difference of the two component equilibrium residuals.
    g = L.z - r * V.z
    h = v - u + entropy_mix + V.a - L.a + V.z - L.z - delta * L.ax
    G = active ? q - qx + V.ax - L.ax : 0.0
    all(isfinite, (g, h, G)) || return nothing

    # Deflate the continuum of identical-phase solutions.
    separation = max(u - v, abs(delta))
    weight = min(1.0, (separation / 0.35)^2)
    merit = max(abs(g), abs(h), abs(G)) / weight
    return (; L, V, y, r, delta, g, h, G, merit)
end

function _local_stability(f, T, p, active)
    p.K > 0.0 || return false
    active || return true
    x = p.s.x
    c = _curvature(f, T, p)
    return isfinite(c) &&
        p.K * (1.0 + x[1] * x[2] * c) -
        x[1] * x[2] * p.zx^2 > 0.0
end

function _bubble_result(f, T, p, active)
    L, V = p.L, p.V
    V.rho < L.rho * (1.0 - 1.0e-6) || return nothing
    _local_stability(f, T, L, active) || return nothing
    _local_stability(f, T, V, active) || return nothing
    pressure = R * T * V.rho * V.z
    isfinite(pressure) && pressure > 0.0 || return nothing

    # Confirm that the liquid and vapor correspond to the outer density
    # roots at their respective compositions and a common pressure.
    tL = pressure * L.s.scale / (R * T)
    tV = pressure * V.s.scale / (R * T)
    rootsL = _roots(L.s, tL, _branches(L.s))
    rootsV = _roots(V.s, tV, _branches(V.s))
    (isempty(rootsL) || isempty(rootsV)) && return nothing
    eL = last(rootsL)
    eV = first(rootsV)
    abs(eL - L.e) <= 2.0e-6 * L.e || return nothing
    abs(eV - V.e) <= 2.0e-6 * V.e || return nothing
    rhoL = eL / L.s.scale
    rhoV = eV / V.s.scale
    rhoL > rhoV || return nothing

    # Independent fugacity check after polishing both densities.
    aL = _alpha(L.s, eL)
    aV = _alpha(V.s, eV)
    lpL = _lnphi(f, T, L.s.x, rhoL, aL, tL / eL)
    lpV = _lnphi(f, T, V.s.x, rhoV, aV, tV / eV)
    err = 0.0
    for i in 1:2
        if L.s.x[i] > 0.0
            diff = log(L.s.x[i]) + lpL[i] - log(p.y[i]) - lpV[i]
            err = max(err, abs(diff))
        end
    end
    isfinite(err) && err <= 2.0e-7 || return nothing
    y = [p.y[1], p.y[2]]
    y ./= sum(y)
    return (P_Pa=pressure, y_vapor=y, rho_liquid_mol_m3=rhoL,
            rho_vapor_mol_m3=rhoV, converged=true)
end

function _newton_bubble(f, T, x, qx, active, u0, v0, q0)
    u, v, q = u0, v0, q0
    p = _pair_data(f, T, x, qx, active, u, v, q)
    p === nothing && return nothing
    for _ in 1:75
        if p.merit <= 2.0e-11
            return _bubble_result(f, T, p, active)
        end
        L, V = p.L, p.V
        # The pressure equation and the vapor-weighted chemical potential
        # equation eliminate the vapor variables from the liquid step.
        D = L.K * (1.0 - p.r) - p.r * p.delta * L.zx
        isfinite(D) && abs(D) > 1.0e-15 || return nothing
        du = (-p.g - p.r * p.h) / D
        rhs = (L.K + p.delta * L.zx) * du - p.h
        if active
            w = p.y[1] * p.y[2]
            B = 1.0 + w * _curvature(f, T, V)
            C = w * V.zx
            det = V.K * B - C * V.zx
            isfinite(det) && abs(det) > 1.0e-15 || return nothing
            rhs2 = L.zx * du - p.G
            dv = (B * rhs - C * rhs2) / det
            dq = (V.K * rhs2 - V.zx * rhs) / det
        else
            abs(V.K) > 1.0e-15 || return nothing
            dv = rhs / V.K
            dq = 0.0
        end
        all(isfinite, (du, dv, dq)) || return nothing
        factor = inv(max(1.0, abs(du) / 0.35, abs(dv) / 2.5,
                         abs(dq) / 4.0))
        accepted = false
        for _ in 1:26
            un = u + factor * du
            vn = v + factor * dv
            qn = q + factor * dq
            trial = _pair_data(f, T, x, qx, active, un, vn, qn)
            if trial !== nothing &&
               trial.merit < p.merit * (1.0 - 1.0e-4 * factor)
                u, v, q = un, vn, qn
                p = trial
                accepted = true
                break
            end
            factor *= 0.5
        end
        if !accepted
            if p.merit < 5.0e-9
                return _bubble_result(f, T, p, active)
            end
            return nothing
        end
    end
    return nothing
end

# Ideal-vapor estimates from the liquid residual chemical potentials.
function _ideal_seed(L, x, qx, active)
    u = log(L.rho)
    if active
        q = clamp(qx + L.ax, -690.0, 690.0)
        logsum = _logadd(log(x[1]) + x[2] * L.ax,
                         log(x[2]) - x[1] * L.ax)
    else
        q = 0.0
        logsum = 0.0
    end
    v = u + L.a + L.z - 1.0 + logsum
    return u, v, q
end

function _try_seed(f, T, x, qx, active, L, q, v, cap)
    y = active ? _fractions(q) : x
    sy = _mix(f, T, y)
    u = log(L.rho)
    vstart = min(v, log(cap / sy.scale), u + log(0.82))
    return _newton_bubble(f, T, x, qx, active, u, vstart, q)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute a binary isothermal bubble point from equality of pressure and
component fugacity. Pure endpoints of the binary are supported.
A failed search returns converged=false and NaN numerical outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, f = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    _positive_vector(molar_mass_g_mol, 2, "molar mass")
    s = _checkmix(_mix(f, T, x))
    active = x[1] > 0.0 && x[2] > 0.0
    qx = active ? log(x[1]) - log(x[2]) : 0.0
    failed = (P_Pa=NaN, y_vapor=[NaN, NaN],
              rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
              converged=false)
    intervals = _branches(s)
    isempty(intervals) && return failed

    # When distinct mechanical branches exist, initialize on the dense
    # branch at zero or low positive pressure, then try intermediate
    # pressures in the overlap of the two branches.
    if length(intervals) >= 2
        vlo, vhi = first(intervals)
        pmaxv = _reduced_p(s, vhi)
        for j in length(intervals):-1:2
            llo, lhi = intervals[j]
            pmin = max(0.0, _reduced_p(s, llo))
            pmax = min(pmaxv, _reduced_p(s, lhi))
            levels = Float64[]
            if _reduced_p(s, llo) < 0.0
                push!(levels, 0.0)
            end
            if pmax > pmin
                for fraction in (0.5, 0.15, 0.85)
                    push!(levels, pmin + fraction * (pmax - pmin))
                end
            else
                upper = _reduced_p(s, lhi)
                if upper > pmin
                    push!(levels, pmin + min(0.01, 0.1 * (upper - pmin)))
                end
            end
            for target in levels
                eL = _invert(s, target, llo, lhi)
                eL === nothing && continue
                L = _phase_data(f, T, x, eL / s.scale, active)
                L === nothing && continue
                u, v, q = _ideal_seed(L, x, qx, active)
                ans = _try_seed(f, T, x, qx, active, L, q, v, 0.065)
                ans !== nothing && return ans
                if target > 0.0 && target < pmaxv
                    eV = _invert(s, target, vlo, vhi)
                    if eV !== nothing && eV > 0.0
                        v_same = log(eV / s.scale)
                        ans = _newton_bubble(f, T, x, qx, active,
                                             u, v_same, qx)
                        ans !== nothing && return ans
                        if active
                            ans = _try_seed(f, T, x, qx, active, L,
                                            q, v_same, 0.16)
                            ans !== nothing && return ans
                        end
                    end
                end
            end
        end
    elseif !active
        return failed
    end

    # Binary coexistence may occur even on a monotone fixed-x isotherm.
    # Explore dense and intermediate liquid states in both enrichment
    # directions without requiring pure-component critical properties.
    if active
        for eL in (0.40, 0.34, 0.29, 0.245, 0.205, 0.17, 0.14,
                   0.115, 0.09, 0.065, 0.48, 0.54, 0.035)
            L = _phase_data(f, T, x, eL / s.scale, true)
            L === nothing && continue
            L.K > 0.0 || continue
            u, vi, qi = _ideal_seed(L, x, qx, true)
            ans = _try_seed(f, T, x, qx, true, L, qi, vi, 0.09)
            ans !== nothing && return ans
            # Additional seeds use an approximate mechanical equilibrium.
            vp = L.z > 0.0 ? u + log(L.z / 0.8) : vi
            direction = L.ax >= 0.0 ? 1.0 : -1.0
            for shift in (0.5 * L.ax, 2.0 * direction, 5.0 * direction,
                          -2.0 * direction, 0.0)
                q = clamp(qx + shift, -690.0, 690.0)
                ans = _try_seed(f, T, x, qx, true, L, q, vp, 0.145)
                ans !== nothing && return ans
            end
        end
    end
    return failed
end