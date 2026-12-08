# Bracketed scalar solver, used for spinodals and logarithmic saturation
# pressure. Density roots additionally use safeguarded Newton steps.
function _bisect(f, lo, hi; maxiter=100)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) || return NaN
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) || return NaN
    for _ in 1:maxiter
        mid = lo + (hi - lo) / 2.0
        fm = f(mid)
        isfinite(fm) || return NaN
        if fm == 0.0 ||
           hi - lo <= 8.0 * eps(Float64) * max(1.0, abs(lo), abs(hi))
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return lo + (hi - lo) / 2.0
end

function _spinodal_edges(T, w)
    grid = sort!(unique!(vcat(
        [0.0],
        10.0 .^ collect(range(-14.0, -2.0; length=96)),
        collect(range(0.01, ETA_SEARCH_MAX; length=640))
    )))
    spinodals = Float64[]
    previous_eta = grid[1]
    previous_slope = _at_eta(T, previous_eta, w).dp_deta
    for eta in grid[2:end]
        slope = _at_eta(T, eta, w).dp_deta
        if isfinite(slope) && isfinite(previous_slope)
            if slope == 0.0
                push!(spinodals, eta)
            elseif previous_slope != 0.0 &&
                   signbit(slope) != signbit(previous_slope)
                root = _bisect(
                    e -> _at_eta(T, e, w).dp_deta, previous_eta, eta)
                isfinite(root) && push!(spinodals, root)
            end
        end
        previous_eta = eta
        previous_slope = slope
    end
    sort!(spinodals)
    edges = [0.0]
    for eta in spinodals
        if eta > edges[end] + 1.0e-13 && eta < ETA_SEARCH_MAX - 1.0e-13
            push!(edges, eta)
        end
    end
    push!(edges, ETA_SEARCH_MAX)
    return edges
end

function _pressure_root(T, P, w, lo, hi)
    flo = _at_eta(T, lo, w).P - P
    fhi = _at_eta(T, hi, w).P - P
    isfinite(flo) && isfinite(fhi) || return NaN
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) || return NaN

    ideal_eta = P * w.q[4] * ANGSTROM3_PER_MOL / (R * T)
    eta = lo < ideal_eta < hi ? ideal_eta : (lo + hi) / 2.0
    best_eta = eta
    best_error = Inf
    tolerance = max(1.0e-9, 1.0e-11 * P)

    for _ in 1:120
        c = _at_eta(T, eta, w)
        residual = c.P - P
        isfinite(residual) || break
        if abs(residual) < best_error
            best_error = abs(residual)
            best_eta = eta
        end
        abs(residual) <= tolerance && return eta

        if signbit(residual) == signbit(flo)
            lo = eta
            flo = residual
        else
            hi = eta
            fhi = residual
        end

        candidate = eta - residual / c.dp_deta
        if !(isfinite(candidate) && lo < candidate < hi)
            candidate = lo + (hi - lo) / 2.0
        end
        candidate == eta && break
        eta = candidate
    end
    return best_eta
end

function _density_roots(T, P, w, edges)
    roots = Float64[]
    for i in 1:(length(edges) - 1)
        lo, hi = edges[i], edges[i + 1]
        pl = _at_eta(T, lo, w).P
        ph = _at_eta(T, hi, w).P
        isfinite(pl) && isfinite(ph) || continue
        min(pl, ph) <= P <= max(pl, ph) || continue
        eta = _pressure_root(T, P, w, lo, hi)
        isfinite(eta) && 0.0 < eta < ETA_MAX || continue
        c = _at_eta(T, eta, w)
        if c.dp_deta > 0.0 && c.Z > 0.0 &&
           abs(c.P - P) <= max(1.0e-5, 5.0e-9 * P)
            if isempty(roots) ||
               all(r -> abs(eta - r) > 1.0e-9 * max(eta, 1.0e-8), roots)
                push!(roots, eta)
            end
        end
    end
    sort!(roots)
    return roots
end

# Treat a fixed composition as a pseudopure fluid to obtain a physically
# informed bubble-point seed. For a true pure fluid this is saturation.
function _pseudo_saturation(T, w, edges)
    length(edges) >= 4 || return nothing
    upper = _at_eta(T, edges[2], w).P
    lower = max(0.0, _at_eta(T, edges[end - 1], w).P)
    isfinite(upper) && isfinite(lower) && upper > lower || return nothing

    span = upper - lower
    plow = lower > 0.0 ? lower + 1.0e-9 * span :
                       max(upper * 1.0e-18, 1.0e-20)
    phigh = upper - 1.0e-9 * span
    0.0 < plow < phigh || return nothing

    function gap(logP)
        P = exp(logP)
        roots = _density_roots(T, P, w, edges)
        length(roots) >= 2 || return NaN
        liquid = _at_eta(T, roots[end], w)
        vapor = _at_eta(T, roots[1], w)
        return _gibbs_reduced(liquid) - _gibbs_reduced(vapor)
    end

    previous_q = NaN
    previous_f = NaN
    for q in range(log(plow), log(phigh); length=72)
        value = gap(q)
        if isfinite(value)
            abs(value) < 1.0e-12 && return exp(q)
            if isfinite(previous_f) && signbit(value) != signbit(previous_f)
                result = _bisect(gap, previous_q, q)
                isfinite(result) && return exp(result)
            end
            previous_q, previous_f = q, value
        end
    end
    return nothing
end

# Both fractions are evaluated explicitly. This preserves trace components
# even when the larger fraction rounds to exactly 1.0.
function _binary_y(u)
    if u >= 0.0
        e = exp(-u)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(u)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _logsumexp(v)
    a = maximum(v)
    return a + log(sum(exp.(v .- a)))
end

# Damped Newton for the small nonlinear equilibrium systems. Finite
# differences here differentiate solver residuals, not EOS properties.
function _newton_system(f, initial; limits, maxiter=45, tolerance=1.0e-9)
    u = Float64.(copy(initial))
    current = f(u)
    current === nothing && return nothing
    n = length(u)

    for _ in 1:maxiter
        all(isfinite, current.r) || return nothing
        error = maximum(abs.(current.r))
        error <= tolerance && return current
        J = zeros(n, n)
        h = 1.0e-4
        for j in 1:n
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            plus, minus = f(up), f(um)
            if plus !== nothing && minus !== nothing
                J[:, j] .= (plus.r .- minus.r) ./ (2.0 * h)
            elseif plus !== nothing
                J[:, j] .= (plus.r .- current.r) ./ h
            elseif minus !== nothing
                J[:, j] .= (current.r .- minus.r) ./ h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        step = try
            -(J \ current.r)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        factor = 1.0
        for j in 1:n
            factor = min(factor, limits[j] / max(abs(step[j]), 1.0e-30))
        end
        step .*= factor

        accepted = false
        alpha = 1.0
        for _ in 1:18
            trial_u = u .+ alpha .* step
            trial = f(trial_u)
            if trial !== nothing && all(isfinite, trial.r)
                trial_error = maximum(abs.(trial.r))
                if trial_error < error * (1.0 - 1.0e-4 * alpha) ||
                   trial_error <= tolerance
                    u, current = trial_u, trial
                    accepted = true
                    break
                end
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return maximum(abs.(current.r)) <= tolerance ? current : nothing
end

function _bubble_evaluation(T, P, x, y, model, wl, edgesl)
    isfinite(P) && P > 0.0 || return nothing
    all(v -> isfinite(v) && v > 0.0, y) || return nothing
    rootsl = _density_roots(T, P, wl, edgesl)
    isempty(rootsl) && return nothing
    wv = _prepare(T, y, model)
    edgesv = _spinodal_edges(T, wv)
    rootsv = _density_roots(T, P, wv, edgesv)
    isempty(rootsv) && return nothing

    left = _chemical(T, rootsl[end], wl, model)
    right = _chemical(T, rootsv[1], wv, model)
    left.rho > right.rho * (1.0 + 1.0e-5) || return nothing
    left.Z > 0.0 && right.Z > 0.0 || return nothing

    lnphil = left.mu .- log(left.Z)
    lnphiv = right.mu .- log(right.Z)
    residual = log.(x) .+ lnphil .- log.(y) .- lnphiv
    all(isfinite, residual) || return nothing
    return (r=residual, P=P, y=copy(y), left=left, right=right,
            lnphil=lnphil, lnphiv=lnphiv)
end

function _bubble_newton(T, initial, x, model, wl, edgesl)
    function objective(u)
        all(isfinite, u) || return nothing
        abs(u[1]) < 80.0 && abs(u[2]) < 700.0 || return nothing
        return _bubble_evaluation(
            T, exp(u[1]), x, _binary_y(u[2]), model, wl, edgesl)
    end
    return _newton_system(
        objective, initial; limits=[2.0, 4.0], maxiter=45, tolerance=1.0e-9)
end

# Independent fallback: simultaneous density/composition coexistence.
# Residual chemical potentials remain defined even for intermediate
# negative-pressure states, so this solver can cross a poor initial
# liquid-density estimate without taking log(P).
function _direct_evaluation(T, u, x, model, wl)
    all(isfinite, u) || return nothing
    -80.0 < u[1] < log(ETA_SEARCH_MAX) || return nothing
    -80.0 < u[2] < log(ETA_SEARCH_MAX) || return nothing
    abs(u[3]) < 700.0 || return nothing

    etal, etav = exp(u[1]), exp(u[2])
    y = _binary_y(u[3])
    wv = _prepare(T, y, model)
    left = _chemical(T, etal, wl, model)
    right = _chemical(T, etav, wv, model)
    left.rho > right.rho * (1.0 + 1.0e-5) || return nothing
    all(isfinite, left.mu) && all(isfinite, right.mu) || return nothing
    density_log = log(left.rho / right.rho)
    rp = (left.rho * left.Z - right.rho * right.Z) /
         (left.rho + right.rho)
    residual = [
        rp,
        log(x[1]) - log(y[1]) + density_log + left.mu[1] - right.mu[1],
        log(x[2]) - log(y[2]) + density_log + left.mu[2] - right.mu[2]
    ]
    all(isfinite, residual) || return nothing
    return (r=residual, y=y, left=left, right=right)
end

function _direct_bubble(T, initial, x, model, wl, edgesl)
    objective = u -> _direct_evaluation(T, u, x, model, wl)
    answer = _newton_system(
        objective, initial; limits=[0.7, 2.0, 3.0],
        maxiter=70, tolerance=5.0e-11)
    answer === nothing && return nothing
    answer.left.dp_deta > 0.0 && answer.right.dp_deta > 0.0 ||
        return nothing
    P = (answer.left.P + answer.right.P) / 2.0
    isfinite(P) && P > 0.0 || return nothing

    # Refine using the independently enumerated vapor and liquid branches.
    initial2 = [log(P), log(answer.y[1]) - log(answer.y[2])]
    return _bubble_newton(T, initial2, x, model, wl, edgesl)
end

function _bubble_result(answer)
    return (
        P_Pa=answer.P,
        y_vapor=copy(answer.y),
        rho_liquid_mol_m3=answer.left.rho,
        rho_vapor_mol_m3=answer.right.rho,
        lnphi_liquid=copy(answer.lnphil),
        lnphi_vapor=copy(answer.lnphiv),
        log_fugacity_residual=copy(answer.r),
        converged=true,
        message="Pressure and fugacity equality converged on distinct mechanically stable branches."
    )
end

function _bubble_failure(n)
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message="No nontrivial bubble point was found within the fluid packing-fraction domain."
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from equality of component fugacities.
Inputs use the same units and validation as `evaluate_state`.

Pure-fluid calls and binary endpoints are also supported. Failure to find
distinct mechanically stable liquid/vapor states returns `converged=false`.
This is a coexistence calculation, not a global mixture stability analysis.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, model, _ = _inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol)
    n = length(x)
    wl = _prepare(T, x, model)
    edgesl = _spinodal_edges(T, wl)
    pseudo = _pseudo_saturation(T, wl, edgesl)

    if n == 1 || any(iszero, x)
        pseudo === nothing && return _bubble_failure(n)
        roots = _density_roots(T, pseudo, wl, edgesl)
        length(roots) >= 2 || return _bubble_failure(n)
        left = _chemical(T, roots[end], wl, model)
        right = _chemical(T, roots[1], wl, model)
        left.rho > right.rho * (1.0 + 1.0e-5) ||
            return _bubble_failure(n)
        lnphil = left.mu .- log(left.Z)
        lnphiv = right.mu .- log(right.Z)
        active = findall(v -> v > 0.0, x)
        residual = lnphil[active] .- lnphiv[active]
        maximum(abs.(residual)) < 1.0e-8 || return _bubble_failure(n)
        return _bubble_result((
            P=pseudo, y=x, left=left, right=right,
            lnphil=lnphil, lnphiv=lnphiv, r=residual
        ))
    end

    pressure_seeds = Vector{Vector{Float64}}()
    direct_seeds = Vector{Vector{Float64}}()
    logx = log.(x)

    if pseudo !== nothing
        initial = _bubble_evaluation(T, pseudo, x, x, model, wl, edgesl)
        if initial !== nothing
            weights = logx .+ initial.lnphil .- initial.lnphiv
            push!(pressure_seeds,
                  [log(pseudo) + _logsumexp(weights), weights[1] - weights[2]])
        end
        push!(pressure_seeds, [log(pseudo), logx[1] - logx[2]])
    end

    # Pure saturation pressures are initialization information only.
    # No component identities or tabulated critical properties are used.
    pure_pressures = Union{Nothing, Float64}[]
    for i in 1:2
        pure = Model([model.m[i]], [model.sigma[i]],
                     [model.epsilon[i]], zeros(1, 1))
        wp = _prepare(T, [1.0], pure)
        push!(pure_pressures, _pseudo_saturation(T, wp, _spinodal_edges(T, wp)))
    end
    if all(p -> p !== nothing, pure_pressures)
        weights = [logx[i] + log(pure_pressures[i]::Float64) for i in 1:2]
        push!(pressure_seeds, [_logsumexp(weights), weights[1] - weights[2]])
    end

    # Liquid chemical potentials provide ideal-vapor estimates of both
    # pressure and composition, including systems with a supercritical
    # pure component.
    liquid_etas = Float64[]
    scale = R * T / (wl.q[4] * ANGSTROM3_PER_MOL)
    low_roots = _density_roots(T, max(1.0e-6, scale * 1.0e-8), wl, edgesl)
    if !isempty(low_roots) && low_roots[end] > 0.08
        push!(liquid_etas, low_roots[end])
    end
    append!(liquid_etas, [0.18, 0.28, 0.38, 0.48, 0.58, 0.66])

    for etal in liquid_etas
        left = _chemical(T, etal, wl, model)
        all(isfinite, left.mu) || continue
        weights = logx .+ left.mu
        logsum = _logsumexp(weights)
        logP = log(left.rho * R * T) + logsum
        uy = weights[1] - weights[2]
        isfinite(logP) && isfinite(uy) && abs(uy) < 690.0 || continue
        if abs(logP) < 75.0
            push!(pressure_seeds, [logP, uy])
        end
        y = _binary_y(uy)
        wv = _prepare(T, y, model)
        maxev = min(0.15, 0.45 * etal * wv.q[4] / wl.q[4])
        maxev > 1.0e-14 || continue
        logev = log(etal * wv.q[4] / wl.q[4]) + logsum
        ev = exp(clamp(logev, log(1.0e-14), log(maxev)))
        push!(direct_seeds, [log(etal), log(ev), uy])
    end

    # Try informed pressure/composition seeds first.
    for seed in pressure_seeds
        answer = _bubble_newton(T, seed, x, model, wl, edgesl)
        answer !== nothing && return _bubble_result(answer)
    end

    # A density formulation supplies a separate route if phase-root
    # availability prevents the pressure formulation from starting.
    for seed in direct_seeds
        for change in (0.0, -1.5, 1.0)
            initial = copy(seed)
            initial[2] += change
            answer = _direct_bubble(T, initial, x, model, wl, edgesl)
            answer !== nothing && return _bubble_result(answer)
        end
    end

    return _bubble_failure(n)
end