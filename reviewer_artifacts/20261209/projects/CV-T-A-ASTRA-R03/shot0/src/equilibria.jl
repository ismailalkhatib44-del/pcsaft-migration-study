function bisect_sign(f, left, right; maxiter=120)
    lo, hi = Float64(left), Float64(right)
    flo, fhi = f(lo), f(hi)
    isfinite(flo) && isfinite(fhi) ||
        throw(ErrorException("Nonfinite function at bracket boundary"))
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ArgumentError("root is not bracketed"))
    for iteration in 1:maxiter
        mid = (lo + hi) / 2.0
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("Nonfinite function inside bracket"))
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
        hi - lo <= 8.0 * eps(Float64) * max(1.0, abs(mid)) &&
            return (lo + hi) / 2.0
    end
    (lo + hi) / 2.0
end

# Resolve spinodal sign changes before solving for pressure. Logarithmic
# sampling covers dilute roots; uniform sampling covers the dense region.
# Stationary points divide the isotherm into monotone pressure intervals.
function stationary_bounds(T, t)
    grid = vcat(0.0,
        exp.(range(log(1.0e-13), log(1.0e-3); length=96)),
        collect(range(0.0015, ETA_MAX; length=1024)))
    bounds = Float64[0.0]
    previous_eta = grid[1]
    previous_D = curve(T, previous_eta, t).D
    isfinite(previous_D) ||
        throw(ErrorException("Nonfinite isotherm derivative"))
    for eta in grid[2:end]
        D = curve(T, eta, t).D
        isfinite(D) || throw(ErrorException("Nonfinite isotherm derivative"))
        if D == 0.0
            push!(bounds, eta)
        elseif previous_D != 0.0 && signbit(D) != signbit(previous_D)
            root = bisect_sign(e -> curve(T, e, t).D, previous_eta, eta)
            if root - bounds[end] > 1.0e-12
                push!(bounds, root)
            end
        end
        previous_eta, previous_D = eta, D
    end
    if ETA_MAX - bounds[end] > 1.0e-12
        push!(bounds, ETA_MAX)
    end
    bounds
end

function pressure_root(T, P, t, left, right)
    lo, hi = left, right
    ideal_eta = P / (R * T * t.rho_scale)
    eta = lo < ideal_eta < hi ? ideal_eta : (lo + hi) / 2.0
    best_eta = eta
    best_error = Inf
    for iteration in 1:120
        c = curve(T, eta, t)
        f = c.P - P
        if abs(f) < best_error
            best_eta, best_error = eta, abs(f)
        end
        abs(f) <= max(1.0e-8, 2.0e-12 * P) && return eta
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        if hi - lo <= 4.0 * eps(Float64) * max(abs(eta), 1.0e-12)
            return best_eta
        end
        trial = c.D > 0.0 ? eta - f / (R * T * t.rho_scale * c.D) : NaN
        eta = isfinite(trial) && lo < trial < hi ? trial : (lo + hi) / 2.0
    end
    best_eta
end

function density_roots(T, P, t, bounds)
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        curve(T, (lo + hi) / 2.0, t).D > 0.0 || continue
        flo = curve(T, lo, t).P - P
        fhi = curve(T, hi, t).P - P
        if flo <= 0.0 && fhi >= 0.0
            eta = pressure_root(T, P, t, lo, hi)
            c = curve(T, eta, t)
            if c.D > 0.0 && eta > 0.0 && eta < ETA_MAX &&
                    abs(c.P - P) <= 1.0e-7 + 1.0e-8 * P
                if isempty(roots) || abs(eta - roots[end]) > 1.0e-11
                    push!(roots, eta)
                end
            end
        end
    end
    roots
end

function logistic_pair(w)
    if w >= 0.0
        e = exp(-w)
        [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(w)
        [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function mu_logrho_derivatives(s, rho, x)
    a = s.jet
    average = sum(x[j] * a.h[1][j + 2] for j in eachindex(x))
    [rho * (2.0 * a.d[1] + rho * a.h[1][1] +
        a.h[1][i + 2] - average) for i in eachindex(x)]
end

# Bubble unknowns are log(rho_L), log(rho_V), and log(y1/y2).
# Equal total chemical potentials use log(rho*x)+mu_res/(RT), so trial
# liquid pressures may be negative without an invalid logarithm of Z.
function bubble_system(T, u, x, p, pressure_scale)
    all(isfinite, u) || return nothing
    abs(u[3]) < 600.0 || return nothing
    rhoL, rhoV = exp(u[1]), exp(u[2])
    isfinite(rhoL) && isfinite(rhoV) && rhoV > 0.0 &&
        rhoL > rhoV * (1.0 + 1.0e-5) || return nothing
    y = logistic_pair(u[3])
    local L, V
    try
        L = raw_state(T, rhoL, x, p)
        V = raw_state(T, rhoV, y, p)
    catch err
        err isa DomainError || rethrow()
        return nothing
    end
    isfinite(L.D) && isfinite(V.D) && L.D > 0.0 && V.D > 0.0 ||
        return nothing

    F = [
        (L.P - V.P) / pressure_scale,
        u[1] - u[2] + log(x[1]) - log(y[1]) + L.mu[1] - V.mu[1],
        u[1] - u[2] + log(x[2]) - log(y[2]) + L.mu[2] - V.mu[2]
    ]
    all(isfinite, F) || return nothing
    dmuL = mu_logrho_derivatives(L, rhoL, x)
    dmuV = mu_logrho_derivatives(V, rhoV, y)
    av = V.jet
    dy = y[1] * y[2]
    dZdw = rhoV * (av.h[1][3] - av.h[1][4]) * dy
    weighted_h = sum(y[j] * (av.h[j + 2][3] - av.h[j + 2][4])
        for j in 1:2)
    dmudw = [dy * (rhoV * (av.h[1][3] - av.h[1][4]) +
        av.h[i + 2][3] - av.h[i + 2][4] - weighted_h) for i in 1:2]

    J = zeros(3, 3)
    J[1, 1] = rhoL * R * T * L.D / pressure_scale
    J[1, 2] = -rhoV * R * T * V.D / pressure_scale
    J[1, 3] = -rhoV * R * T * dZdw / pressure_scale
    J[2, 1] = 1.0 + dmuL[1]
    J[3, 1] = 1.0 + dmuL[2]
    J[2, 2] = -1.0 - dmuV[1]
    J[3, 2] = -1.0 - dmuV[2]
    J[2, 3] = -y[2] - dmudw[1]
    J[3, 3] = y[1] - dmudw[2]
    all(isfinite, J) || return nothing
    (F=F, J=J, L=L, V=V, rhoL=rhoL, rhoV=rhoV, y=y)
end

function newton_bubble(T, initial, x, p, pressure_scale)
    u = copy(initial)
    for iteration in 1:100
        s = bubble_system(T, u, x, p, pressure_scale)
        s === nothing && return nothing
        cost = norm(s.F, Inf)
        if cost < 2.0e-9
            P = (s.L.P + s.V.P) / 2.0
            if P > 0.0 && s.rhoL > s.rhoV * (1.0 + 1.0e-3) &&
                    abs(s.L.P - s.V.P) <= 1.0e-6 + 1.0e-8 * P
                return (P=P, y=s.y, rhoL=s.rhoL, rhoV=s.rhoV,
                    residual=cost, iterations=iteration)
            end
            return nothing
        end
        local step
        try
            step = -(s.J \ s.F)
        catch err
            err isa SingularException || rethrow()
            return nothing
        end
        all(isfinite, step) || return nothing
        scale = max(1.0, abs(step[1]) / 0.7,
            abs(step[2]) / 0.9, abs(step[3]) / 2.5)
        step ./= scale
        accepted = false
        lambda = 1.0
        for backtrack in 1:26
            trial = u .+ lambda .* step
            st = bubble_system(T, trial, x, p, pressure_scale)
            if st !== nothing &&
                    norm(st.F, Inf) < cost * (1.0 - 1.0e-4 * lambda)
                u = trial
                accepted = true
                break
            end
            lambda *= 0.5
        end
        accepted || return nothing
    end
    nothing
end

function bubble_branches_valid(T, result, tL, boundsL, p)
    rootsL = density_roots(T, result.P, tL, boundsL)
    isempty(rootsL) && return false
    rhoL = rootsL[end] * tL.rho_scale
    abs(rhoL / result.rhoL - 1.0) < 2.0e-6 || return false
    tV = thermal_terms(T, result.y, p)
    boundsV = stationary_bounds(T, tV)
    rootsV = density_roots(T, result.P, tV, boundsV)
    isempty(rootsV) && return false
    rhoV = rootsV[1] * tV.rho_scale
    abs(rhoV / result.rhoV - 1.0) < 2.0e-6
end

# Pure-component saturation, also used at binary composition endpoints.
function pure_bubble(T, x, t, bounds)
    length(bounds) >= 4 || return nothing
    pmax = curve(T, bounds[2], t).P
    pmin = curve(T, bounds[end - 1], t).P
    pmax > max(0.0, pmin) || return nothing
    span = pmax - max(0.0, pmin)
    low = max(pmax * 1.0e-10, max(0.0, pmin) + span * 1.0e-10)
    high = pmax - span * 1.0e-9
    high > low > 0.0 || return nothing

    function difference(logP)
        P = exp(logP)
        roots = density_roots(T, P, t, bounds)
        length(roots) >= 2 || return NaN
        eV, eL = roots[1], roots[end]
        L, V = curve(T, eL, t), curve(T, eV, t)
        L.a + L.Z - V.a - V.Z + log(eL / eV)
    end

    lo, hi = log(low), log(high)
    flo, fhi = difference(lo), difference(hi)
    if isfinite(flo) && isfinite(fhi) && signbit(flo) == signbit(fhi) && pmin <= 0.0
        for iteration in 1:8
            lo -= log(100.0)
            flo = difference(lo)
            isfinite(flo) || break
            signbit(flo) != signbit(fhi) && break
        end
    end
    isfinite(flo) && isfinite(fhi) && signbit(flo) != signbit(fhi) ||
        return nothing
    logP = bisect_sign(difference, lo, hi)
    P = exp(logP)
    roots = density_roots(T, P, t, bounds)
    length(roots) >= 2 || return nothing
    rhoL, rhoV = roots[end] * t.rho_scale, roots[1] * t.rho_scale
    residual = abs(difference(logP))
    residual < 1.0e-7 && rhoL > rhoV * (1.0 + 1.0e-3) || return nothing
    (P=P, y=copy(x), rhoL=rhoL, rhoV=rhoV, residual=residual, iterations=0)
end

function bubble_output(result)
    (P_Pa=result.P, y_vapor=result.y,
        rho_liquid_mol_m3=result.rhoL, rho_vapor_mol_m3=result.rhoV,
        equilibrium_residual=result.residual, iterations=result.iterations,
        converged=true, message="")
end

function failed_bubble(x)
    (P_Pa=NaN, y_vapor=copy(x), rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN, equilibrium_residual=Inf, iterations=0,
        converged=false,
        message="No distinct stable liquid/vapor bubble point was found; the temperature or composition may be outside the two-phase region.")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal bubble calculation using equal pressure and component
chemical potentials. Density and vapor composition are solved together.
A failed calculation returns `converged=false` and NaN scalar results.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij)
    T = positive_scalar("T_K", T_K)
    x, p = prepare_inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(DimensionMismatch("bubble_point requires two components"))
    positive_vector("molar_mass_g_mol", molar_mass_g_mol, 2)
    tL = thermal_terms(T, x, p)
    boundsL = stationary_bounds(T, tL)

    if x[1] == 0.0 || x[2] == 0.0
        result = pure_bubble(T, x, tL, boundsL)
        return result === nothing ? failed_bubble(x) : bubble_output(result)
    end

    # Estimate incipient vapor activities from a dense liquid at small pressure.
    # Additional density seeds provide recovery when that liquid branch does
    # not extend to zero pressure. None of these seeds depend on component names.
    seeds = Float64[]
    smallP = R * T * tL.rho_scale * 1.0e-7
    roots0 = density_roots(T, smallP, tL, boundsL)
    if !isempty(roots0) && roots0[end] > 0.04
        push!(seeds, roots0[end])
    end
    append!(seeds, (0.35, 0.45, 0.25, 0.55, 0.65))
    if length(boundsL) >= 4
        push!(seeds, boundsL[end - 1] +
            0.25 * (ETA_MAX - boundsL[end - 1]))
    end

    for eta0 in seeds
        curve(T, eta0, tL).D > 0.0 || continue
        rhoL0 = eta0 * tL.rho_scale
        L0 = raw_state(T, rhoL0, x, p)
        logs = [log(x[i]) + L0.mu[i] for i in 1:2]
        all(isfinite, logs) || continue
        shift = maximum(logs)
        logsum = shift + log(sum(exp.(logs .- shift)))
        logP0 = log(R * T * rhoL0) + logsum
        isfinite(logP0) || continue
        P0 = exp(clamp(logP0, log(1.0e-6),
            log(10.0 * R * T * tL.rho_scale)))
        w0 = logs[1] - logs[2]
        abs(w0) < 600.0 || continue
        y0 = logistic_pair(w0)

        liquid_roots = density_roots(T, P0, tL, boundsL)
        if !isempty(liquid_roots)
            trialL = liquid_roots[end] * tL.rho_scale
            if trialL > 0.6 * rhoL0
                rhoL0 = trialL
            end
        end

        tV = thermal_terms(T, y0, p)
        boundsV = stationary_bounds(T, tV)
        vapor_roots = density_roots(T, P0, tV, boundsV)
        rhoV0 = isempty(vapor_roots) ? P0 / (R * T) :
            vapor_roots[1] * tV.rho_scale
        vapor_cap = 0.85 * boundsV[2] * tV.rho_scale
        rhoV0 = min(rhoV0, vapor_cap, 0.75 * rhoL0)
        rhoV0 > 0.0 || continue
        pressure_scale = max(1.0, min(P0, R * T * rhoL0))

        for factor in (1.0, 0.35, 2.0)
            rhoV = min(factor * rhoV0, vapor_cap, 0.8 * rhoL0)
            initial = [log(rhoL0), log(rhoV), w0]
            result = newton_bubble(T, initial, x, p, pressure_scale)
            if result !== nothing && bubble_branches_valid(T, result, tL, boundsL, p)
                return bubble_output(result)
            end
        end
    end
    failed_bubble(x)
end