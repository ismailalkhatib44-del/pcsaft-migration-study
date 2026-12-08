# These are numerical search nodes, not thermodynamic reference values.
const _ETA_GRID = sort!(unique(vcat(
    [0.0],
    exp.(collect(range(log(1.0e-12), log(0.02); length=96))),
    collect(range(0.02, ETA_MAX * (1.0 - 2.0e-12); length=641))
)))

struct _Curve{C}
    c::C
    bounds::Vector{Float64}
end

function _stationary_point(c, left, right, dl, dr)
    for iteration in 1:90
        mid = left + (right - left) / 2.0
        _, dm = _pressure_gradient(mid, c)
        isfinite(dm) || return nothing
        dm == 0.0 && return mid
        if signbit(dm) == signbit(dl)
            left = mid
            dl = dm
        else
            right = mid
            dr = dm
        end
        right - left <= 2.0e-13 * max(abs(mid), 1.0e-200) &&
            return left + (right - left) / 2.0
    end
    return left + (right - left) / 2.0
end

function _curve(c)
    stations = Float64[]
    previous_eta = _ETA_GRID[1]
    _, previous_d = _pressure_gradient(previous_eta, c)
    for eta in _ETA_GRID[2:end]
        _, derivative = _pressure_gradient(eta, c)
        if isfinite(previous_d) && isfinite(derivative)
            if derivative == 0.0
                push!(stations, eta)
            elseif previous_d != 0.0 &&
                   signbit(previous_d) != signbit(derivative)
                station = _stationary_point(
                    c, previous_eta, eta, previous_d, derivative)
                station !== nothing && push!(stations, station)
            end
        end
        previous_eta = eta
        previous_d = derivative
    end
    bounds = sort!(unique(vcat(
        [0.0], stations, [_ETA_GRID[end]]
    )))
    return _Curve(c, bounds)
end

function _refine_pressure_root(c, P, left, right)
    fl = _pressure_eta(left, c) - P
    fr = _pressure_eta(right, c) - P
    isfinite(fl) && isfinite(fr) || return nothing
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) != signbit(fr) || return nothing

    slope0 = R * c.T * 6.0 /
             (PI * c.s3 * NUMBER_DENSITY_SCALE)
    ideal_eta = P / slope0
    eta = left < ideal_eta < right ?
          ideal_eta : left + (right - left) / 2.0
    tolerance = max(2.0e-8, 1.0e-11 * P)

    for iteration in 1:110
        value, derivative = _pressure_gradient(eta, c)
        f = value - P
        if !isfinite(f)
            eta = left + (right - left) / 2.0
            continue
        end
        abs(f) <= tolerance && return eta
        if signbit(f) == signbit(fl)
            left = eta
            fl = f
        else
            right = eta
            fr = f
        end
        mid = left + (right - left) / 2.0
        (mid == left || mid == right) && return eta
        candidate = eta - f / derivative
        if isfinite(candidate) && left < candidate < right
            eta = candidate
        else
            eta = mid
        end
    end
    return eta
end

function _admissible_root(eta, c, P)
    eta !== nothing || return false
    0.0 < eta < ETA_MAX || return false
    value, derivative = _pressure_gradient(eta, c)
    isfinite(value) && isfinite(derivative) || return false
    abs(value - P) <= max(1.0e-6, 5.0e-9 * P) || return false
    slope0 = R * c.T * 6.0 /
             (PI * c.s3 * NUMBER_DENSITY_SCALE)
    # Permit roundoff at a marginal critical root.
    derivative >= -1.0e-10 * abs(slope0) || return false
    n = 6.0 * eta / (PI * c.s3)
    eos = _helmholtz(n, c)
    return isfinite(eos.a) && isfinite(eos.Z) && eos.Z > 0.0
end

function _roots(curve::_Curve, P)
    c = curve.c
    candidates = Float64[]
    for i in 1:(length(curve.bounds) - 1)
        eta = _refine_pressure_root(
            c, P, curve.bounds[i], curve.bounds[i + 1])
        _admissible_root(eta, c, P) && push!(candidates, eta)
    end

    # A supplementary pressure scan helps recover a root if very closely
    # spaced stationary points were unresolved by the derivative scan.
    if isempty(candidates)
        for i in 1:(length(_ETA_GRID) - 1)
            left = _ETA_GRID[i]
            right = _ETA_GRID[i + 1]
            fl = _pressure_eta(left, c) - P
            fr = _pressure_eta(right, c) - P
            if isfinite(fl) && isfinite(fr) &&
               (fl == 0.0 || fr == 0.0 || signbit(fl) != signbit(fr))
                eta = _refine_pressure_root(c, P, left, right)
                _admissible_root(eta, c, P) && push!(candidates, eta)
            end
        end
    end

    sort!(candidates)
    result = Float64[]
    for eta in candidates
        if isempty(result) ||
           abs(eta - result[end]) >
           1.0e-8 * max(abs(eta), abs(result[end]), 1.0e-300)
            push!(result, eta)
        end
    end
    return result
end

function _reduced_g(eta, c)
    point = _helmholtz(6.0 * eta / (PI * c.s3), c)
    return point.a + point.Z - 1.0 - log(point.Z)
end

function _failed_state(n, phase, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, P_Pa=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN,
        lnphi=fill(NaN, n), mu_res_over_RT=fill(NaN, n),
        eta=NaN, phase=phase, converged=false, message=message
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous one- or two-component state. phase is "stable",
"vapor", or "liquid". Vapor/liquid select the lowest/highest admissible
density root; stable minimizes homogeneous molar Gibbs energy.

Returns rho_mol_m3, Z, Ares_J_mol, Hres_J_mol, Sres_J_mol_K,
lnphi, and converged, plus mass density and diagnostic quantities.
Sres_J_mol_K uses an ideal gas at the same T and molar density, matching
the supplied public entropy convention. Sres_TP_J_mol_K uses an ideal
gas at the same T and P; it equals Sres_J_mol_K + R*log(Z) (A.47).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    ph = _phase(phase)
    c = _prepare(T, xx, p)
    curve = _curve(c)
    roots = _roots(curve, P)
    isempty(roots) && return _failed_state(
        length(xx), ph, "No admissible density root with pressure closure")

    eta = if ph == "vapor"
        roots[1]
    elseif ph == "liquid"
        roots[end]
    else
        roots[argmin([_reduced_g(root, c) for root in roots])]
    end
    rho = _eta_to_rho(eta, c)
    properties = _properties(T, rho, xx, p, masses)
    properties === nothing && return _failed_state(
        length(xx), ph, "Nonfinite fugacity or residual properties")
    closure = abs(properties.P_Pa - P) <= max(1.0e-6, 5.0e-9 * P)
    return merge(properties, (
        phase=ph,
        converged=properties.converged && closure
    ))
end

function _failed_bubble(message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message
    )
end

function _pure_difference(curve, P)
    roots = _roots(curve, P)
    length(roots) >= 2 || return nothing
    rhol = _eta_to_rho(roots[end], curve.c)
    rhov = _eta_to_rho(roots[1], curve.c)
    rhol > rhov * (1.0 + 1.0e-7) || return nothing
    value = _reduced_g(roots[end], curve.c) -
            _reduced_g(roots[1], curve.c)
    isfinite(value) || return nothing
    return (f=value, etaL=roots[end], etaV=roots[1])
end

function _saturation(curve)
    length(curve.bounds) >= 4 || return nothing
    levels = [_pressure_eta(eta, curve.c)
              for eta in curve.bounds[2:(end - 1)]]
    all(isfinite, levels) || return nothing
    upper = maximum(levels)
    lower_station = minimum(levels)
    upper > 0.0 || return nothing
    if lower_station > 0.0
        span = upper - lower_station
        span > 0.0 || return nothing
        lower = lower_station + 1.0e-8 * span
        upper = upper - 1.0e-8 * span
    else
        lower = max(1.0e-6, upper * 1.0e-14)
        upper *= 1.0 - 1.0e-8
    end
    lower < upper || return nothing

    previous = nothing
    previous_u = NaN
    for u in range(log(lower), log(upper); length=97)
        point = _pure_difference(curve, exp(u))
        point === nothing && continue
        if abs(point.f) <= 1.0e-9
            return (P_Pa=exp(u), etaL=point.etaL, etaV=point.etaV)
        end
        if previous !== nothing &&
           signbit(previous.f) != signbit(point.f)
            ul = previous_u
            ur = u
            fl = previous.f
            best = point
            ubest = u
            for iteration in 1:85
                um = ul + (ur - ul) / 2.0
                mid = _pure_difference(curve, exp(um))
                mid === nothing && return nothing
                best = mid
                ubest = um
                if abs(mid.f) <= 1.0e-9
                    return (P_Pa=exp(um), etaL=mid.etaL, etaV=mid.etaV)
                end
                if signbit(mid.f) == signbit(fl)
                    ul = um
                    fl = mid.f
                else
                    ur = um
                end
            end
            abs(best.f) <= 1.0e-7 || return nothing
            return (P_Pa=exp(ubest), etaL=best.etaL, etaV=best.etaV)
        end
        previous = point
        previous_u = u
    end
    return nothing
end

function _logit_pair(q)
    if q >= 0.0
        t = exp(-q)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(q)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _logsumexp(a, b)
    high = max(a, b)
    return high + log(exp(a - high) + exp(b - high))
end

function _bubble_eval(T, x, p, curveL, u, q; curveV=nothing)
    isfinite(u) && isfinite(q) || return nothing
    -690.0 < u < 690.0 && -690.0 < q < 690.0 || return nothing
    P = exp(u)
    y = _logit_pair(q)
    cv = curveV === nothing ? _curve(_prepare(T, y, p)) : curveV
    rl = _roots(curveL, P)
    rv = _roots(cv, P)
    isempty(rl) || isempty(rv) && return nothing
    if isempty(rl) || isempty(rv)
        return nothing
    end
    rhol = _eta_to_rho(rl[end], curveL.c)
    rhov = _eta_to_rho(rv[1], cv.c)
    rhol > rhov * (1.0 + 1.0e-7) || return nothing
    cl = _chemical(T, rhol, x, p)
    cvchem = _chemical(T, rhov, y, p)
    cl !== nothing && cvchem !== nothing || return nothing
    residual = log.(x) .+ cl.lnphi .- log.(y) .- cvchem.lnphi
    all(isfinite, residual) || return nothing
    return (
        residual=residual, score=maximum(abs.(residual)),
        P_Pa=P, y=y, rhol=rhol, rhov=rhov, curveV=cv
    )
end

function _bubble_column(T, x, p, curveL, u, q, base, column)
    h = 2.0e-4
    if column == 1
        plus = _bubble_eval(T, x, p, curveL, u + h, q;
                            curveV=base.curveV)
        minus = _bubble_eval(T, x, p, curveL, u - h, q;
                             curveV=base.curveV)
    else
        plus = _bubble_eval(T, x, p, curveL, u, q + h)
        minus = _bubble_eval(T, x, p, curveL, u, q - h)
    end
    if plus !== nothing && minus !== nothing
        return (plus.residual .- minus.residual) ./ (2.0 * h)
    elseif plus !== nothing
        return (plus.residual .- base.residual) ./ h
    elseif minus !== nothing
        return (base.residual .- minus.residual) ./ h
    end
    return nothing
end

function _newton_bubble(T, x, p, curveL, u, q; start=nothing)
    base = start === nothing ? _bubble_eval(T, x, p, curveL, u, q) : start
    base === nothing && return nothing
    for iteration in 1:55
        base.score <= 2.0e-8 && return base
        r1, r2 = base.residual
        fixed_u = _logsumexp(log(base.y[1]) + r1,
                             log(base.y[2]) + r2)
        fixed_q = r1 - r2
        directions = Tuple{Float64,Float64}[]
        col1 = _bubble_column(T, x, p, curveL, u, q, base, 1)
        col2 = _bubble_column(T, x, p, curveL, u, q, base, 2)
        if col1 !== nothing && col2 !== nothing
            a, c = col1
            b, d = col2
            determinant = a * d - b * c
            scale = max(abs(a * d), abs(b * c), 1.0e-30)
            if isfinite(determinant) &&
               abs(determinant) > 1.0e-12 * scale
                du = (-r1 * d + b * r2) / determinant
                dq = (c * r1 - a * r2) / determinant
                isfinite(du) && isfinite(dq) &&
                    push!(directions, (du, dq))
            end
        end
        if isfinite(fixed_u) && isfinite(fixed_q)
            push!(directions, (fixed_u, fixed_q))
        end
        accepted = false
        for (du0, dq0) in directions
            limiter = max(1.0, abs(du0) / 1.2, abs(dq0) / 3.0)
            du = du0 / limiter
            dq = dq0 / limiter
            for power in 0:9
                factor = 0.5^power
                unew = u + factor * du
                qnew = q + factor * dq
                trial = _bubble_eval(T, x, p, curveL, unew, qnew)
                if trial !== nothing &&
                   (trial.score <= 2.0e-8 ||
                    trial.score < base.score * (1.0 - 1.0e-4 * factor))
                    u = unew
                    q = qnew
                    base = trial
                    accepted = true
                    break
                end
            end
            accepted && break
        end
        accepted || return nothing
    end
    return base.score <= 2.0e-8 ? base : nothing
end

function _bubble_result(point, x, masses)
    return (
        P_Pa=point.P_Pa,
        y_vapor=copy(point.y),
        rho_liquid_mol_m3=point.rhol,
        rho_vapor_mol_m3=point.rhov,
        rho_liquid_kg_m3=point.rhol * sum(x .* masses) * 1.0e-3,
        rho_vapor_kg_m3=point.rhov * sum(point.y .* masses) * 1.0e-3,
        fugacity_log_residual=copy(point.residual),
        converged=true
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve a binary isothermal bubble point using fugacity equality.
Returns P_Pa, y_vapor, rho_liquid_mol_m3, rho_vapor_mol_m3,
and converged. Pure-component endpoints are treated by saturation.
A supercritical system or unsuccessful numerical search returns
converged=false, with NaN output fields.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    masses = _masses(molar_mass_g_mol, 2)
    curveL = _curve(_prepare(T, x, p))

    if x[1] == 0.0 || x[2] == 0.0
        sat = _saturation(curveL)
        sat === nothing && return _failed_bubble(
            "No resolved pure-component saturation at this temperature")
        rhol = _eta_to_rho(sat.etaL, curveL.c)
        rhov = _eta_to_rho(sat.etaV, curveL.c)
        return (
            P_Pa=sat.P_Pa,
            y_vapor=copy(x),
            rho_liquid_mol_m3=rhol,
            rho_vapor_mol_m3=rhov,
            rho_liquid_kg_m3=rhol * sum(x .* masses) * 1.0e-3,
            rho_vapor_kg_m3=rhov * sum(x .* masses) * 1.0e-3,
            converged=true
        )
    end

    pure_curves = [
        _curve(_prepare(T, [1.0, 0.0], p)),
        _curve(_prepare(T, [0.0, 1.0], p))
    ]
    pure_sats = [_saturation(curve) for curve in pure_curves]
    seed_pressures = Vector{Float64}(undef, 2)
    for i in 1:2
        sat = pure_sats[i]
        if sat !== nothing
            seed_pressures[i] = sat.P_Pa
        else
            characteristic = R * T /
                (NUMBER_DENSITY_SCALE * p.m[i] * p.sigma[i]^3)
            seed_pressures[i] = characteristic *
                exp(clamp(-3.0 * p.m[i] * p.epsilon[i] / T, -60.0, 0.0))
        end
    end
    all(v -> isfinite(v) && v > 0.0, seed_pressures) ||
        return _failed_bubble("Could not construct finite starting states")

    P0 = sum(x .* seed_pressures)
    qx = log(x[1]) - log(x[2])
    q0 = qx + log(seed_pressures[1]) - log(seed_pressures[2])
    q0 = clamp(q0, -680.0, 680.0)
    first = _newton_bubble(T, x, p, curveL, log(P0), q0)
    first !== nothing && return _bubble_result(first, x, masses)

    pressures = [P0 * factor for factor in (0.15, 0.4, 1.0, 2.5, 6.0)]
    for eta in curveL.bounds[2:(end - 1)]
        level = _pressure_eta(eta, curveL.c)
        if isfinite(level) && level > 0.0
            append!(pressures, [0.15 * level, 0.5 * level, 0.9 * level])
        end
    end
    pressures = sort!(unique(filter(
        value -> isfinite(value) && value > 0.0, pressures)))
    qs = unique(clamp.(
        [q0, qx, qx - 2.0, qx + 2.0, qx - 5.0, qx + 5.0,
         log(0.05 / 0.95), log(0.95 / 0.05)],
        -680.0, 680.0
    ))
    candidates = Any[]
    for q in qs
        y = _logit_pair(q)
        cv = _curve(_prepare(T, y, p))
        for pressure in pressures
            u = log(pressure)
            point = _bubble_eval(T, x, p, curveL, u, q; curveV=cv)
            if point !== nothing
                push!(candidates, (score=point.score, u=u, q=q, point=point))
            end
        end
    end
    sort!(candidates; by=point -> point.score)
    for candidate in Iterators.take(candidates, 8)
        solution = _newton_bubble(
            T, x, p, curveL, candidate.u, candidate.q;
            start=candidate.point)
        solution !== nothing && return _bubble_result(solution, x, masses)
    end
    return _failed_bubble(
        "No distinct liquid/vapor solution met pressure and fugacity tolerances")
end