const BUBBLE_TOL = 1.0e-8
const PHASE_GAP = 1.0e-5

function _bubble_failure(n, message)
    (
        P_Pa = NaN, y_vapor = fill(NaN, n),
        rho_liquid_mol_m3 = NaN, rho_vapor_mol_m3 = NaN,
        fugacity_residual = NaN, converged = false, message = message,
    )
end

function _component_model(model, i)
    Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1))
end

function _pure_trial(p, top, u)
    isfinite(u) && -700.0 < u < 700.0 || return nothing
    P = exp(u)
    roots = _admissible_roots(_density_roots(p, P, top))
    length(roots) >= 2 || return nothing
    vapor, liquid = roots[1], roots[end]
    liquid.rho > vapor.rho * (1.0 + PHASE_GAP) || return nothing
    fv = vapor.Ared + vapor.Z - 1.0 - log(vapor.Z)
    fl = liquid.Ared + liquid.Z - 1.0 - log(liquid.Z)
    f = fl - fv
    isfinite(f) || return nothing
    (u = u, P = P, rhoL = liquid.rho, rhoV = vapor.rho, f = f)
end

# EOS-only pure saturation estimate; no critical-property or vapor-pressure table.
function _pure_saturation(model::Model, T::Float64)
    p = _prepare(model, T, [1.0])
    _prepared_ok(p) || return nothing
    top = _topology(p)
    top.ok && length(top.bounds) > 2 || return nothing
    pressures = Float64[]
    for e in top.bounds[2:(end - 1)]
        k = _safe_kernel(p, e)
        k === nothing && return nothing
        k.P > 0.0 && push!(pressures, k.P)
    end
    isempty(pressures) && return nothing
    peak = maximum(pressures)
    umax = min(699.0, log(peak) + log1p(-1.0e-9))
    umin = max(-699.0, log(peak) - 60.0)
    umin < umax || return nothing
    grid = collect(range(umin, umax; length = 100))
    for P in pressures
        for factor in (1.0 - 1.0e-7, 1.0 + 1.0e-7)
            u = log(P) + log(factor)
            umin <= u <= umax && push!(grid, u)
        end
    end
    sort!(grid)
    unique!(grid)
    previous = nothing
    for u in grid
        q = _pure_trial(p, top, u)
        q === nothing && continue
        abs(q.f) <= 2.0e-9 && return q
        if previous !== nothing && signbit(q.f) != signbit(previous.f)
            left, right = previous.u, q.u
            fl = previous.f
            for _ in 1:90
                mid = 0.5 * left + 0.5 * right
                z = _pure_trial(p, top, mid)
                z === nothing && return nothing
                abs(z.f) <= 2.0e-9 && return z
                if signbit(z.f) == signbit(fl)
                    left, fl = mid, z.f
                else
                    right = mid
                end
                right - left <= 2.0e-13 && break
            end
            return nothing
        end
        previous = q
    end
    nothing
end

function _softmax2(v::Float64)
    v = clamp(v, -699.0, 699.0)
    if v >= 0.0
        e = exp(-v)
        [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(v)
        [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _logsum2(a, b)
    c = max(a, b)
    c + log(exp(a - c) + exp(b - c))
end

function _coupled_trial(model, T, x, lp, ltop, u::Float64, v::Float64)
    isfinite(u) && isfinite(v) && -699.0 <= u <= 699.0 || return nothing
    P = exp(u)
    y = _softmax2(v)
    lr = _phase_root(lp, P, "liquid", ltop)
    lr === nothing && return nothing
    vp = _prepare(model, T, y)
    _prepared_ok(vp) || return nothing
    vtop = _topology(vp)
    vtop.ok || return nothing
    vr = _phase_root(vp, P, "vapor", vtop)
    vr === nothing && return nothing
    liquid = _properties(model, T, x, lr.rho)
    vapor = _properties(model, T, y, vr.rho)
    liquid === nothing && return nothing
    vapor === nothing && return nothing
    f1 = log(x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1]
    f2 = log(x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
    isfinite(f1) && isfinite(f2) || return nothing
    (
        u = u, v = clamp(v, -699.0, 699.0), P = P, y = y,
        rhoL = lr.rho, rhoV = vr.rho,
        f1 = f1, f2 = f2, norm = max(abs(f1), abs(f2)),
    )
end

_distinct_phases(t) = t.rhoL > t.rhoV * (1.0 + PHASE_GAP)
_accepted_bubble(t) = t.norm <= BUBBLE_TOL && _distinct_phases(t)

function _bubble_result(t)
    (
        P_Pa = t.P, y_vapor = copy(t.y),
        rho_liquid_mol_m3 = t.rhoL, rho_vapor_mol_m3 = t.rhoV,
        fugacity_residual = t.norm, converged = true,
        message = "Converged nontrivial vapor-liquid bubble point",
    )
end

function _fd_column(model, T, x, lp, ltop, t, coordinate)
    step = 2.0e-4
    if coordinate == 1
        plus = _coupled_trial(model, T, x, lp, ltop, t.u + step, t.v)
        minus = _coupled_trial(model, T, x, lp, ltop, t.u - step, t.v)
    else
        plus = _coupled_trial(model, T, x, lp, ltop, t.u, t.v + step)
        minus = _coupled_trial(model, T, x, lp, ltop, t.u, t.v - step)
    end
    if plus !== nothing && minus !== nothing
        return ((plus.f1 - minus.f1) / (2.0 * step),
                (plus.f2 - minus.f2) / (2.0 * step))
    elseif plus !== nothing
        return ((plus.f1 - t.f1) / step, (plus.f2 - t.f2) / step)
    elseif minus !== nothing
        return ((t.f1 - minus.f1) / step, (t.f2 - minus.f2) / step)
    end
    nothing
end

function _newton_bubble(model, T, x, lp, ltop, u, v)
    t = _coupled_trial(model, T, x, lp, ltop, Float64(u), Float64(v))
    t === nothing && return nothing
    for _ in 1:45
        _accepted_bubble(t) && return t
        t.norm <= BUBBLE_TOL && return nothing
        col1 = _fd_column(model, T, x, lp, ltop, t, 1)
        col2 = _fd_column(model, T, x, lp, ltop, t, 2)
        col1 === nothing && return nothing
        col2 === nothing && return nothing
        j11, j21 = col1
        j12, j22 = col2
        det = j11 * j22 - j12 * j21
        if isfinite(det) && abs(det) > 1.0e-11 *
           max(1.0, abs(j11 * j22), abs(j12 * j21))
            du = (-j22 * t.f1 + j12 * t.f2) / det
            dv = (j21 * t.f1 - j11 * t.f2) / det
        else
            # Regularized least-squares step if the two-equation Jacobian is ill conditioned.
            reg = 1.0e-6 * max(1.0, j11^2 + j21^2 + j12^2 + j22^2)
            aa = j11^2 + j21^2 + reg
            bb = j11 * j12 + j21 * j22
            cc = j12^2 + j22^2 + reg
            rr1 = -j11 * t.f1 - j21 * t.f2
            rr2 = -j12 * t.f1 - j22 * t.f2
            determinant = aa * cc - bb^2
            isfinite(determinant) && determinant > 0.0 || return nothing
            du = (cc * rr1 - bb * rr2) / determinant
            dv = (aa * rr2 - bb * rr1) / determinant
        end
        isfinite(du) && isfinite(dv) || return nothing
        scaling = max(1.0, abs(du) / 2.0, abs(dv) / 5.0)
        du /= scaling
        dv /= scaling
        accepted = nothing
        alpha = 1.0
        for _ in 1:12
            next = _coupled_trial(
                model, T, x, lp, ltop,
                clamp(t.u + alpha * du, -699.0, 699.0),
                clamp(t.v + alpha * dv, -699.0, 699.0),
            )
            if next !== nothing &&
               (next.norm < t.norm * (1.0 - 1.0e-4 * alpha) ||
                _accepted_bubble(next))
                accepted = next
                break
            end
            alpha *= 0.5
        end
        accepted === nothing && return nothing
        t = accepted
    end
    _accepted_bubble(t) ? t : nothing
end

# At fixed pressure, solve vapor composition by normalized fugacity iteration.
function _fixed_vapor(model, T, x, lp, ltop, u, v)
    v = clamp(Float64(v), -699.0, 699.0)
    previous_delta = NaN
    damping = 0.65
    for _ in 1:75
        t = _coupled_trial(model, T, x, lp, ltop, Float64(u), v)
        t === nothing && return nothing
        delta = t.f1 - t.f2
        if abs(delta) <= 2.0e-9
            return _distinct_phases(t) ? t : nothing
        end
        if isfinite(previous_delta) && signbit(delta) != signbit(previous_delta)
            damping = max(0.2, 0.8 * damping)
        end
        change = clamp(damping * delta, -20.0, 20.0)
        newv = clamp(v + change, -699.0, 699.0)
        newv == v && return nothing
        previous_delta = delta
        v = newv
    end
    nothing
end

function _bracket_bubble(model, T, x, lp, ltop, left_trial, right_trial)
    left, right = left_trial, right_trial
    for _ in 1:75
        u = 0.5 * left.u + 0.5 * right.u
        v = 0.5 * left.v + 0.5 * right.v
        t = _fixed_vapor(model, T, x, lp, ltop, u, v)
        if t === nothing
            return _newton_bubble(model, T, x, lp, ltop, u, v)
        end
        _accepted_bubble(t) && return t
        fl = 0.5 * (left.f1 + left.f2)
        ft = 0.5 * (t.f1 + t.f2)
        if signbit(fl) == signbit(ft)
            left = t
        else
            right = t
        end
        right.u - left.u <= 2.0e-12 && break
    end
    _newton_bubble(model, T, x, lp, ltop,
                   0.5 * left.u + 0.5 * right.u,
                   0.5 * left.v + 0.5 * right.v)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Isothermal bubble point with explicit parameters. Binary liquid composition is
held fixed. Pure fluids and binary pure endpoints use EOS saturation equations.
A collapsed homogeneous solution is not accepted as a bubble point.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model, x = _validated(x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    n = length(x)
    active = findall(v -> v > 0.0, x)
    if length(active) == 1
        i = active[1]
        pure = _pure_saturation(_component_model(model, i), T)
        pure === nothing &&
            return _bubble_failure(n, "No resolved pure-fluid saturation at this temperature")
        y = zeros(n)
        y[i] = 1.0
        return (
            P_Pa = pure.P, y_vapor = y,
            rho_liquid_mol_m3 = pure.rhoL, rho_vapor_mol_m3 = pure.rhoV,
            fugacity_residual = abs(pure.f), converged = true,
            message = "Converged pure-fluid saturation",
        )
    end

    lp = _prepare(model, T, x)
    _prepared_ok(lp) ||
        return _bubble_failure(n, "Nonfinite prepared liquid EOS")
    ltop = _topology(lp)
    ltop.ok || return _bubble_failure(n, ltop.message)
    scale = R * T / _volume_factor(lp)
    isfinite(scale) && scale > 0.0 ||
        return _bubble_failure(n, "Pressure scale was not finite")

    saturation = [_pure_saturation(_component_model(model, i), T) for i in 1:2]
    seeds = Tuple{Float64,Float64}[]
    vx = log(x[1]) - log(x[2])
    preferred_v = vx
    if saturation[1] !== nothing && saturation[2] !== nothing
        ell1 = log(x[1]) + log(saturation[1].P)
        ell2 = log(x[2]) + log(saturation[2].P)
        u = _logsum2(ell1, ell2)
        preferred_v = ell1 - ell2
        for shift in (0.0, -0.7, 0.7)
            push!(seeds, (u + shift, preferred_v))
        end
    else
        for i in 1:2
            if saturation[i] !== nothing
                u = log(saturation[i].P) - log(max(x[i], 0.05))
                v = i == 1 ? -4.0 : 4.0
                preferred_v = v
                for shift in (0.0, 1.5, 3.0)
                    push!(seeds, (u + shift, v))
                end
            end
        end
    end
    # Generic dimensionless pressure seeds, independent of compound identities.
    for factor in (0.005, 0.03, 0.15, 0.7)
        push!(seeds, (log(scale) + log(factor), preferred_v))
    end
    push!(seeds, (log(scale) + log(0.03), 4.0))
    push!(seeds, (log(scale) + log(0.03), -4.0))
    unique!(seeds)
    for (u, v) in seeds
        t = _newton_bubble(model, T, x, lp, ltop, u, v)
        t !== nothing && return _bubble_result(t)
    end

    # Fallback: pressure continuation and bracketing of the normalization residual.
    umin = max(-698.0, log(scale) - 30.0)
    umax = min(698.0, log(scale) + log(max(30.0, 30.0 * lp.mbar)))
    umin < umax || return _bubble_failure(n, "No finite bubble pressure interval")
    grid = collect(range(umin, umax; length = 55))
    for (u, _) in seeds
        umin <= u <= umax && push!(grid, u)
    end
    for e in ltop.bounds[2:(end - 1)]
        k = _safe_kernel(lp, e)
        if k !== nothing && k.P > 0.0
            for factor in (0.8, 1.0 - 1.0e-6, 1.0 + 1.0e-6, 1.2)
                u = log(k.P) + log(factor)
                umin <= u <= umax && push!(grid, u)
            end
        end
    end
    sort!(grid)
    unique!(grid)
    previous = nothing
    best = nothing
    warm_v = preferred_v
    for u in grid
        t = nothing
        for v in unique([warm_v, preferred_v, 4.0, -4.0])
            t = _fixed_vapor(model, T, x, lp, ltop, u, v)
            t !== nothing && break
        end
        t === nothing && continue
        warm_v = t.v
        _accepted_bubble(t) && return _bubble_result(t)
        if best === nothing || t.norm < best.norm
            best = t
        end
        if previous !== nothing
            fl = 0.5 * (previous.f1 + previous.f2)
            fr = 0.5 * (t.f1 + t.f2)
            if signbit(fl) != signbit(fr)
                z = _bracket_bubble(model, T, x, lp, ltop, previous, t)
                z !== nothing && return _bubble_result(z)
            end
        end
        if t.norm < 0.25
            z = _newton_bubble(model, T, x, lp, ltop, t.u, t.v)
            z !== nothing && return _bubble_result(z)
        end
        previous = t
    end
    if best !== nothing
        z = _newton_bubble(model, T, x, lp, ltop, best.u, best.v)
        z !== nothing && return _bubble_result(z)
    end
    _bubble_failure(n, "No nontrivial vapor-liquid bubble point converged in the physical domain")
end