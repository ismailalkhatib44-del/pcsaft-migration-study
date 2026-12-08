struct Isotherm
    T::Float64
    x::Vector{Float64}
    model::Model
    c3::Float64
    cuts::Vector{Float64}
    pressures::Vector{Float64}
end

_at(profile::Isotherm, eta) =
    _point(profile.T, eta, profile.x, profile.model, profile.c3)

function _bisect_zero(f, left, right, fl, fr)
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) != signbit(fr) ||
        throw(ArgumentError("root is not bracketed"))
    for _ in 1:100
        mid = left + 0.5 * (right - left)
        (mid == left || mid == right) && return mid
        fm = f(mid)
        isfinite(fm) ||
            throw(DomainError(mid, "nonfinite derivative in root bracketing"))
        fm == 0.0 && return mid
        if signbit(fl) != signbit(fm)
            right = mid
            fr = fm
        else
            left = mid
            fl = fm
        end
        right - left <= 8.0 * eps(Float64) *
            max(abs(left), abs(right), 1.0e-6) &&
            return left + 0.5 * (right - left)
    end
    return left + 0.5 * (right - left)
end

function _golden_extreme(f, left, right, sense)
    golden = (sqrt(5.0) - 1.0) / 2.0
    u = right - golden * (right - left)
    v = left + golden * (right - left)
    fu = sense * f(u)
    fv = sense * f(v)
    for _ in 1:48
        if fu < fv
            right = v
            v = u
            fv = fu
            u = right - golden * (right - left)
            fu = sense * f(u)
        else
            left = u
            u = v
            fu = fv
            v = left + golden * (right - left)
            fv = sense * f(v)
        end
    end
    return fu < fv ? u : v
end

# Locate pressure turning points independently of the target pressure.
# Refining extrema of dP/deta helps detect a narrow negative-slope region
# even when two nearby spinodals fall between adjacent scan points.
function _make_profile(T, x, model)
    c3 = _c3(T, x, model)
    grid = vcat(
        [0.0],
        exp.(collect(range(log(1.0e-14), log(1.0e-2); length=56))),
        collect(range(0.0, ETA_UPPER; length=257)),
    )
    sort!(grid)
    unique!(grid)

    cache = Dict{Float64,Float64}()
    function slope(eta)
        return get!(cache, eta) do
            point = _point(T, eta, x, model, c3)
            _finite_point(point) ||
                throw(DomainError(eta, "nonfinite EOS while scanning density"))
            point.dpdeta
        end
    end

    derivatives = [slope(eta) for eta in grid]
    extra = Float64[]
    for k in 2:(length(grid) - 1)
        a, b, c = derivatives[k - 1], derivatives[k], derivatives[k + 1]
        if b <= a && b <= c && (b < a || b < c)
            push!(extra, _golden_extreme(slope, grid[k - 1], grid[k + 1], 1.0))
        elseif b >= a && b >= c && (b > a || b > c)
            push!(extra, _golden_extreme(slope, grid[k - 1], grid[k + 1], -1.0))
        end
    end
    append!(grid, extra)
    sort!(grid)
    unique!(grid)

    cuts = [0.0]
    for k in 1:(length(grid) - 1)
        left, right = grid[k], grid[k + 1]
        fl, fr = slope(left), slope(right)
        fl == 0.0 && push!(cuts, left)
        if signbit(fl) != signbit(fr) && fl != 0.0 && fr != 0.0
            push!(cuts, _bisect_zero(slope, left, right, fl, fr))
        end
        fr == 0.0 && push!(cuts, right)
    end
    push!(cuts, ETA_UPPER)
    sort!(cuts)
    unique!(cuts)
    pressures = [_point(T, eta, x, model, c3).P for eta in cuts]
    return Isotherm(T, copy(x), model, c3, cuts, pressures)
end

_pressure_ok(point, P) =
    _finite_point(point) && point.Z > 0.0 &&
    abs(point.P - P) <= 2.0e-6 + 2.0e-8 * P

function _pressure_root(profile, P, left, right, pl, pr)
    fl = pl - P
    fr = pr - P
    fl <= 0.0 && fr >= 0.0 && pr > pl || return nothing
    fl == 0.0 && return _at(profile, left)
    fr == 0.0 && return _at(profile, right)

    fraction = clamp((P - pl) / (pr - pl), 0.05, 0.95)
    eta = left + fraction * (right - left)
    if left == 0.0
        ideal = P * NUMBER_FACTOR * profile.c3 / (R * profile.T)
        left < ideal < right && (eta = ideal)
    end

    best = nothing
    best_error = Inf
    target_tolerance = 2.0e-8 + 2.0e-10 * P
    for iteration in 1:150
        point = _at(profile, eta)
        _finite_point(point) || return nothing
        residual = point.P - P
        if abs(residual) < best_error
            best = point
            best_error = abs(residual)
        end
        abs(residual) <= target_tolerance && return point

        if residual < 0.0
            left = eta
        else
            right = eta
        end
        trial = point.dpdeta > 0.0 ?
            eta - residual / point.dpdeta : NaN
        if !isfinite(trial) || !(left < trial < right) || iteration % 8 == 0
            trial = left + 0.5 * (right - left)
        end
        (trial == eta || trial == left || trial == right) && break
        eta = trial
    end
    best !== nothing && _pressure_ok(best, P) && return best
    return nothing
end

function _density_points(profile, P)
    result = NamedTuple[]
    for k in 1:(length(profile.cuts) - 1)
        left, right = profile.cuts[k], profile.cuts[k + 1]
        right > left || continue
        middle = _at(profile, left + 0.5 * (right - left))
        middle.dpdeta > 0.0 || continue
        pl, pr = profile.pressures[k], profile.pressures[k + 1]
        pl <= P <= pr || continue
        point = _pressure_root(profile, P, left, right, pl, pr)
        point === nothing && continue
        if _pressure_ok(point, P) && point.dpdrho > 0.0 && point.rho > 0.0
            push!(result, point)
        end
    end
    sort!(result; by=point -> point.rho)
    distinct = NamedTuple[]
    for point in result
        if isempty(distinct) ||
           abs(point.rho - distinct[end].rho) >
               1.0e-10 * max(point.rho, distinct[end].rho)
            push!(distinct, point)
        end
    end
    return distinct
end

function _bubble_failure(n, message)
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message=message,
    )
end

function _bubble_success(evaluation, iterations)
    y = evaluation.y ./ sum(evaluation.y)
    return (
        P_Pa=evaluation.P,
        y_vapor=y,
        rho_liquid_mol_m3=evaluation.L.rho,
        rho_vapor_mol_m3=evaluation.V.rho,
        lnphi_liquid=evaluation.lnL,
        lnphi_vapor=evaluation.lnV,
        max_log_fugacity_residual=evaluation.error,
        liquid_pressure_residual_Pa=evaluation.L.P - evaluation.P,
        vapor_pressure_residual_Pa=evaluation.V.P - evaluation.P,
        iterations=iterations,
        converged=true,
        message="Distinct vapor-liquid phases converged",
    )
end

function _logsumexp(a, b)
    top = max(a, b)
    return top + log1p(exp(-abs(a - b)))
end

function _logistic_pair(q)
    if q >= 0.0
        e = exp(-q)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(q)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _separate_phases(liquid, vapor)
    return liquid.rho > vapor.rho * (1.0 + 1.0e-6)
end

function _bubble_eval(profile, logpressure, q, vapor_cache)
    isfinite(logpressure) && isfinite(q) || return nothing
    -650.0 < logpressure < 650.0 && abs(q) < 700.0 || return nothing
    P = exp(logpressure)
    y = _logistic_pair(q)
    all(v -> v > 0.0 && isfinite(v), y) || return nothing
    try
        liquids = _density_points(profile, P)
        isempty(liquids) && return nothing
        liquid = liquids[end]
        vprofile = get!(vapor_cache, q) do
            _make_profile(profile.T, y, profile.model)
        end
        vapors = _density_points(vprofile, P)
        isempty(vapors) && return nothing
        vapor = vapors[1]
        _separate_phases(liquid, vapor) || return nothing

        lnL = _lnphi(liquid, profile.x)
        lnV = _lnphi(vapor, y)
        r1 = log(profile.x[1]) + lnL[1] - log(y[1]) - lnV[1]
        r2 = log(profile.x[2]) + lnL[2] - log(y[2]) - lnV[2]
        all(isfinite, (r1, r2)) || return nothing
        return (
            P=P, y=y, L=liquid, V=vapor, r=(r1, r2),
            error=max(abs(r1), abs(r2)), lnL=lnL, lnV=lnV,
        )
    catch err
        if err isa DomainError || err isa OverflowError
            return nothing
        end
        rethrow()
    end
end

function _bubble_column(profile, lp, q, current, which, vapor_cache)
    h = 1.0e-4
    for _ in 1:5
        plus = which == 1 ?
            _bubble_eval(profile, lp + h, q, vapor_cache) :
            _bubble_eval(profile, lp, q + h, vapor_cache)
        minus = which == 1 ?
            _bubble_eval(profile, lp - h, q, vapor_cache) :
            _bubble_eval(profile, lp, q - h, vapor_cache)
        if plus !== nothing && minus !== nothing
            return (
                (plus.r[1] - minus.r[1]) / (2.0 * h),
                (plus.r[2] - minus.r[2]) / (2.0 * h),
            )
        elseif plus !== nothing
            return (
                (plus.r[1] - current.r[1]) / h,
                (plus.r[2] - current.r[2]) / h,
            )
        elseif minus !== nothing
            return (
                (current.r[1] - minus.r[1]) / h,
                (current.r[2] - minus.r[2]) / h,
            )
        end
        h *= 0.2
    end
    return nothing
end

function _limited_step(dp, dq)
    scale = max(1.0, abs(dp) / 2.0, abs(dq) / 4.0)
    return dp / scale, dq / scale
end

function _bubble_linesearch(profile, lp, q, dp, dq, current, vapor_cache)
    all(isfinite, (dp, dq)) || return nothing
    dp, dq = _limited_step(dp, dq)
    for k in 0:10
        factor = 0.5^k
        lpnew = lp + factor * dp
        qnew = q + factor * dq
        candidate = _bubble_eval(profile, lpnew, qnew, vapor_cache)
        if candidate !== nothing &&
           (candidate.error < current.error * (1.0 - 1.0e-4 * factor) ||
            candidate.error < 2.0e-8)
            return (lp=lpnew, q=qnew, evaluation=candidate)
        end
    end
    return nothing
end

function _bubble_newton(profile, lp, q, vapor_cache)
    current = _bubble_eval(profile, lp, q, vapor_cache)
    current === nothing && return nothing
    for iteration in 1:45
        current.error < 2.0e-8 &&
            return _bubble_success(current, iteration)
        c1 = _bubble_column(profile, lp, q, current, 1, vapor_cache)
        c2 = _bubble_column(profile, lp, q, current, 2, vapor_cache)
        accepted = nothing
        if c1 !== nothing && c2 !== nothing
            a, c = c1
            b, d = c2
            det = a * d - b * c
            determinant_scale = max(1.0, abs(a * d) + abs(b * c))
            if isfinite(det) && abs(det) > 1.0e-12 * determinant_scale
                r1, r2 = current.r
                dp = (-d * r1 + b * r2) / det
                dq = (c * r1 - a * r2) / det
                accepted = _bubble_linesearch(
                    profile, lp, q, dp, dq, current, vapor_cache)
            end
        end

        # Fugacity-ratio substitution is a fallback when the local
        # two-variable Newton system is singular or its step is rejected.
        if accepted === nothing
            w1 = log(current.y[1]) + current.r[1]
            w2 = log(current.y[2]) + current.r[2]
            dp = _logsumexp(w1, w2)
            dq = (w1 - w2) - q
            accepted = _bubble_linesearch(
                profile, lp, q, dp, dq, current, vapor_cache)
        end
        accepted === nothing && return nothing
        lp = accepted.lp
        q = accepted.q
        current = accepted.evaluation
    end
    current.error < 2.0e-8 && return _bubble_success(current, 45)
    return nothing
end

function _pure_eval(profile, lp, active)
    P = exp(lp)
    points = _density_points(profile, P)
    length(points) >= 2 || return nothing
    vapor, liquid = points[1], points[end]
    _separate_phases(liquid, vapor) || return nothing
    lnL = _lnphi(liquid, profile.x)
    lnV = _lnphi(vapor, profile.x)
    residual = lnL[active] - lnV[active]
    isfinite(residual) || return nothing
    return (
        P=P, y=copy(profile.x), L=liquid, V=vapor,
        r=(residual, 0.0), error=abs(residual), lnL=lnL, lnV=lnV,
    )
end

function _pure_refine(profile, active, left, right, el, er)
    best = el.error < er.error ? el : er
    for iteration in 1:100
        mid = left + 0.5 * (right - left)
        em = _pure_eval(profile, mid, active)
        em === nothing && return nothing
        em.error < best.error && (best = em)
        em.error < 2.0e-8 &&
            return _bubble_success(em, iteration)
        if signbit(el.r[1]) != signbit(em.r[1])
            right = mid
            er = em
        else
            left = mid
            el = em
        end
        right - left < 2.0e-13 && break
    end
    best.error < 2.0e-8 && return _bubble_success(best, 100)
    return nothing
end

function _pure_bubble(profile)
    n = length(profile.x)
    length(profile.cuts) >= 4 ||
        return _bubble_failure(n, "No distinct pure-fluid vapor-liquid branches at this temperature")
    active = findfirst(v -> v > 0.0, profile.x)
    active === nothing &&
        return _bubble_failure(n, "No active component")

    # The first stable interval is the vapor branch and the last stable
    # interval is the liquid branch.
    upper_spinodal = profile.pressures[2]
    lower_spinodal = max(0.0, profile.pressures[end - 1])
    upper_spinodal > lower_spinodal ||
        return _bubble_failure(n, "No overlapping vapor-liquid pressure interval")
    width = upper_spinodal - lower_spinodal
    upper = upper_spinodal - max(1.0e-9 * width, 8.0 * eps(upper_spinodal))
    lower = if lower_spinodal > 0.0
        lower_spinodal + max(1.0e-9 * width, 8.0 * eps(lower_spinodal))
    else
        max(upper_spinodal * 1.0e-14, floatmin(Float64) * 100.0)
    end
    0.0 < lower < upper ||
        return _bubble_failure(n, "Coexistence pressure interval is numerically unresolved")

    previous = nothing
    previous_lp = NaN
    for lp in range(log(lower), log(upper); length=96)
        evaluation = _pure_eval(profile, lp, active)
        evaluation === nothing && continue
        evaluation.error < 2.0e-8 &&
            return _bubble_success(evaluation, 0)
        if previous !== nothing &&
           signbit(previous.r[1]) != signbit(evaluation.r[1])
            result = _pure_refine(
                profile, active, previous_lp, lp, previous, evaluation)
            result !== nothing && return result
        end
        previous = evaluation
        previous_lp = lp
    end
    return _bubble_failure(n, "Could not bracket pure-fluid fugacity equality")
end

function _add_start!(starts, lp, q)
    all(isfinite, (lp, q)) || return
    -650.0 < lp < 650.0 && abs(q) < 700.0 || return
    for old in starts
        abs(old[1] - lp) < 1.0e-5 && abs(old[2] - q) < 1.0e-5 && return
    end
    push!(starts, (Float64(lp), Float64(q)))
    return
end

function _solve_bubble(profile)
    n = length(profile.x)
    count(v -> v > 0.0, profile.x) == 1 && return _pure_bubble(profile)

    scale = R * profile.T / (NUMBER_FACTOR * profile.c3)
    interior_positive = [
        profile.pressures[k]
        for k in 2:(length(profile.pressures) - 1)
        if profile.pressures[k] > 0.0
    ]
    base = isempty(interior_positive) ? 0.05 * scale : maximum(interior_positive)
    isfinite(base) && base > 0.0 ||
        return _bubble_failure(n, "Invalid bubble pressure scale")

    pressure_seeds = Float64[
        base * factor for factor in
        (1.0e-7, 1.0e-5, 1.0e-3, 0.01, 0.05, 0.15, 0.35,
         0.65, 0.85, 0.97, 1.05, 2.0, 5.0, 12.0)
    ]
    append!(pressure_seeds, [scale * factor for factor in (0.01, 0.05, 0.15, 0.4)])

    if length(profile.cuts) >= 4
        lo = max(0.0, profile.pressures[end - 1])
        hi = profile.pressures[2]
        if hi > lo
            append!(pressure_seeds, [lo + factor * (hi - lo) for factor in (0.1, 0.5, 0.9)])
        end
    end

    # Initial vapor guesses follow the liquid component fugacities.
    # This is an initialization only; the solved vapor is nonideal.
    starts = Tuple{Float64,Float64}[]
    for P in pressure_seeds
        isfinite(P) && P > 0.0 || continue
        liquids = _density_points(profile, P)
        isempty(liquids) && continue
        lnL = _lnphi(liquids[end], profile.x)
        w1 = log(profile.x[1]) + lnL[1] + log(P)
        w2 = log(profile.x[2]) + lnL[2] + log(P)
        if all(isfinite, (w1, w2))
            q = w1 - w2
            _add_start!(starts, _logsumexp(w1, w2), q)
            _add_start!(starts, log(P), q)
        end
    end

    qx = log(profile.x[1]) - log(profile.x[2])
    for factor in (0.05, 0.5, 2.0), shift in (-5.0, -2.0, 0.0, 2.0, 5.0)
        _add_start!(starts, log(base * factor), qx + shift)
    end

    vapor_cache = Dict{Float64,Isotherm}()
    for (lp, q) in starts
        result = _bubble_newton(profile, lp, q, vapor_cache)
        result !== nothing && return result
    end
    return _bubble_failure(
        n, "No distinct vapor-liquid solution met pressure and fugacity tolerances")
end