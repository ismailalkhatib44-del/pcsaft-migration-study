# Coexistence is solved in log(rho_L), log(rho_V), and logit(y_1).
# The residual equations follow from:
#   P_L = P_V
#   log(rho_L*x_i) + mu_i^res(L)/(RT)
#       = log(rho_V*y_i) + mu_i^res(V)/(RT).
# This avoids nested density solves and remains usable when one composition
# has only one density root at the coexistence pressure.

function logistic(value)
    if value >= 0.0
        q = exp(-value)
        return 1.0 / (1.0 + q)
    end
    q = exp(value)
    return q / (1.0 + q)
end

function bubble_residual(z, T, x, p)
    all(isfinite, z) || return nothing
    all(v -> -70.0 < v < 40.0, z[1:2]) || return nothing
    # Exclude the continuum of identical-phase solutions during iteration.
    z[1] - z[2] > log1p(1.0e-5) || return nothing
    rhoL, rhoV = exp(z[1]), exp(z[2])
    n = length(x)
    if n == 2
        abs(z[3]) <= 35.0 || return nothing
        y1 = logistic(z[3])
        y = [y1, 1.0 - y1]
    else
        y = [1.0]
    end
    isoL = make_isotherm(T, x, p)
    isoV = make_isotherm(T, y, p)
    0.0 < rhoL * isoL.c < ETA_MAX || return nothing
    0.0 < rhoV * isoV.c < ETA_MAX || return nothing
    liquid = chemical_state(T, rhoL, x, p)
    vapor = chemical_state(T, rhoV, y, p)
    all(isfinite, liquid.mu) && all(isfinite, vapor.mu) || return nothing
    all(isfinite, (liquid.P, vapor.P, liquid.Z, vapor.Z)) || return nothing

    f = zeros(n + 1)
    f[1] = liquid.Z - (rhoV / rhoL) * vapor.Z
    for i in 1:n
        f[i + 1] = z[1] + log(x[i]) + liquid.mu[i] -
                   z[2] - log(y[i]) - vapor.mu[i]
    end
    all(isfinite, f) || return nothing
    return (f = f, y = y, liquid = liquid, vapor = vapor,
            isoL = isoL, isoV = isoV)
end

function acceptable_bubble(result)
    result === nothing && return false
    liquid, vapor = result.liquid, result.vapor
    liquid.P > 0.0 && vapor.P > 0.0 || return false
    liquid.rho > (1.0 + 1.0e-4) * vapor.rho || return false
    pressure_slope(result.isoL, liquid.eta) > 0.0 || return false
    pressure_slope(result.isoV, vapor.eta) > 0.0 || return false
    relative_pressure = abs(liquid.P - vapor.P) /
                        max(liquid.P, vapor.P)
    return relative_pressure < 2.0e-8 &&
           maximum(abs, result.f[2:end]) < 2.0e-9
end

function bubble_jacobian(z, base, T, x, p)
    n = length(z)
    J = zeros(n, n)
    h = 2.0e-5
    for j in 1:n
        plus, minus = copy(z), copy(z)
        plus[j] += h
        minus[j] -= h
        rp = bubble_residual(plus, T, x, p)
        rm = bubble_residual(minus, T, x, p)
        if rp !== nothing && rm !== nothing
            J[:, j] = (rp.f .- rm.f) ./ (2.0 * h)
        elseif rp !== nothing
            J[:, j] = (rp.f .- base.f) ./ h
        elseif rm !== nothing
            J[:, j] = (base.f .- rm.f) ./ h
        else
            return nothing
        end
    end
    return all(isfinite, J) ? J : nothing
end

function newton_bubble(initial, T, x, p)
    z = copy(initial)
    current = bubble_residual(z, T, x, p)
    current === nothing && return nothing
    for iteration in 1:100
        if acceptable_bubble(current)
            return merge(current, (iterations = iteration,))
        end
        J = bubble_jacobian(z, current, T, x, p)
        J === nothing && return nothing
        objective = sum(abs2, current.f)
        accepted = false

        # A Newton direction is attempted first. Regularized least-squares
        # directions provide a fallback when the local Jacobian is ill-conditioned.
        for regularization in 0:5
            delta = try
                if regularization == 0
                    -(J \ current.f)
                else
                    scale = max(sum(abs2, J), 1.0)
                    lambda = 10.0^(regularization - 6) * scale
                    -((transpose(J) * J + lambda * I) \
                      (transpose(J) * current.f))
                end
            catch err
                if err isa SingularException || err isa PosDefException ||
                   err isa LAPACKException
                    nothing
                else
                    rethrow()
                end
            end
            delta === nothing && continue
            all(isfinite, delta) || continue
            largest = maximum(abs, delta)
            largest > 1.5 && (delta .*= 1.5 / largest)
            alpha = 1.0
            for backtrack in 1:24
                candidate_z = z .+ alpha .* delta
                candidate = bubble_residual(candidate_z, T, x, p)
                if candidate !== nothing &&
                   sum(abs2, candidate.f) < objective
                    z = candidate_z
                    current = candidate
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return acceptable_bubble(current) ?
           merge(current, (iterations = 100,)) : nothing
end

function bubble_seed(T, rhoL, x, p, vapor_factor)
    liquid = chemical_state(T, rhoL, x, p)
    all(isfinite, liquid.mu) || return nothing

    # An ideal-vapor estimate from liquid chemical potentials supplies both
    # composition and density, without a critical-property database.
    logq = [log(rhoL) + log(x[i]) + liquid.mu[i] for i in eachindex(x)]
    shift = maximum(logq)
    weights = exp.(logq .- shift)
    total = sum(weights)
    y = weights ./ total
    if length(x) == 2
        y1 = clamp(y[1], 1.0e-9, 1.0 - 1.0e-9)
        y = [y1, 1.0 - y1]
    end
    isoV = make_isotherm(T, y, p)
    upper = min(0.7 * rhoL, 0.20 / isoV.c)
    lower = rhoL * exp(-30.0)
    upper > lower || return nothing
    logrhoV = clamp(shift + log(total) + log(vapor_factor),
                    log(lower), log(upper))
    if length(x) == 1
        return [log(rhoL), logrhoV]
    end
    return [log(rhoL), logrhoV, log(y[1]) - log(y[2])]
end

function solve_bubble(T, x, p)
    isoL = make_isotherm(T, x, p)
    turns = turning_points(isoL)
    seeds = Float64[]
    pressure_scale = R * T / isoL.c

    # Dimensionless pressure guesses span dilute through compressed liquids.
    # These are numerical search settings, not fluid-specific correlations.
    for fraction in (0.01, 0.03, 0.1, 0.003, 0.3, 0.001,
                     1.0, 0.0001, 3.0, 0.00001)
        roots = density_roots(isoL, fraction * pressure_scale; turns = turns)
        if !isempty(roots)
            rhoL = last(roots)
            if rhoL * isoL.c > 0.08 &&
               all(v -> abs(log(rhoL / v)) > 1.0e-3, seeds)
                push!(seeds, rhoL)
            end
        end
    end
    for eta in (0.40, 0.30, 0.50, 0.20, 0.60, 0.12)
        push!(seeds, eta / isoL.c)
    end

    for factor in (1.0, 2.0, 0.5)
        for rhoL in seeds
            initial = bubble_seed(T, rhoL, x, p, factor)
            initial === nothing && continue
            solution = newton_bubble(initial, T, x, p)
            solution !== nothing && return solution
        end
    end
    throw(ConvergenceError(
        "bubble solve failed to find distinct mechanically stable phases; " *
        "the temperature/composition may be outside the coexistence region " *
        "or too close to a critical point"))
end