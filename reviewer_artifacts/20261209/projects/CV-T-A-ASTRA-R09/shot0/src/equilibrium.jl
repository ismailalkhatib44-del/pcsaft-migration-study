function _bisect(f, left, right; ftol=0.0)
    fl = f(left)
    fr = f(right)
    (isfinite(fl) && isfinite(fr)) ||
        error("Nonfinite bracket endpoint")
    abs(fl) <= ftol && return left
    abs(fr) <= ftol && return right
    signbit(fl) != signbit(fr) || error("Root is not bracketed")
    best = abs(fl) < abs(fr) ? left : right
    fbest = min(abs(fl), abs(fr))
    for iteration in 1:110
        mid = left + (right - left) / 2
        (mid == left || mid == right) && break
        fm = f(mid)
        isfinite(fm) || error("Nonfinite value during root refinement")
        if abs(fm) < fbest
            best = mid
            fbest = abs(fm)
        end
        abs(fm) <= ftol && return mid
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
            fr = fm
        end
    end
    return best
end

# Enumerate roots throughout the admissible packing-fraction interval.
# Explicit spinodal brackets prevent a narrow pressure loop from being
# missed merely because both sampled pressure residuals have the same sign.
function _density_roots(T, P, x, model)
    scale = _rho_scale(T, x, model)
    grid = Float64[0.0]
    append!(grid, exp.(range(log(1.0e-16), log(0.01); length=110)))
    append!(grid, range(0.01, ETA_MAX; length=650))
    ideal_eta = P / (R * T * scale)
    for factor in (0.25, 0.5, 0.9, 1.0, 1.1, 2.0, 4.0)
        eta = factor * ideal_eta
        if isfinite(eta) && 0 < eta < ETA_MAX
            push!(grid, eta)
        end
    end
    sort!(grid)
    unique!(grid)

    slope(e) = _slope_eta(T, e, x, model, scale)
    spinodals = Float64[]
    previous = grid[1]
    ds_previous = slope(previous)
    for i in 2:length(grid)
        current = grid[i]
        ds = slope(current)
        if isfinite(ds) && isfinite(ds_previous)
            if ds == 0
                push!(spinodals, current)
            elseif ds_previous != 0 && signbit(ds) != signbit(ds_previous)
                push!(spinodals, _bisect(slope, previous, current; ftol=1.0e-12))
            end
        end
        previous = current
        ds_previous = ds
    end
    append!(grid, spinodals)
    sort!(grid)
    unique!(grid)

    f(e) = _eos(T, scale * e, x, model).P - P
    candidates = Float64[]
    previous = grid[1]
    fp = f(previous)
    for i in 2:length(grid)
        current = grid[i]
        fc = f(current)
        if isfinite(fp) && isfinite(fc)
            fp == 0 && push!(candidates, previous)
            fc == 0 && push!(candidates, current)
            if fp != 0 && fc != 0 && signbit(fp) != signbit(fc)
                push!(candidates, _bisect(f, previous, current;
                      ftol=max(1.0e-8, 1.0e-11 * P)))
            end
        end
        previous = current
        fp = fc
    end

    sort!(candidates)
    roots = Float64[]
    for eta in candidates
        rho = eta * scale
        rho > 0 || continue
        q = _eos(T, rho, x, model)
        if isfinite(q.P) && isfinite(q.a) && q.Z > 0 &&
           slope(eta) > 0 &&
           abs(q.P - P) <= max(1.0e-6, 2.0e-8 * P)
            if isempty(roots) || abs(rho - roots[end]) >
               1.0e-8 * max(rho, roots[end], 1.0e-12)
                push!(roots, rho)
            end
        end
    end
    return roots
end

function _logistic_pair(t)
    if t >= 0
        e = exp(-t)
        return [1 / (1 + e), e / (1 + e)]
    else
        e = exp(t)
        return [e / (1 + e), 1 / (1 + e)]
    end
end

# Unknowns are log(rho_L), log(rho_V), and, for a binary,
# log(y_1/y_2). Equality of total chemical potentials is evaluated
# directly, so a negative trial liquid pressure does not require log(Z).
function _coexistence_residual(u, T, x, model)
    all(isfinite, u) || return nothing
    (abs(u[1]) < 700 && abs(u[2]) < 700) || return nothing
    gap = u[1] - u[2]
    gap > 1.0e-5 || return nothing
    binary = length(x) == 2
    if binary
        abs(u[3]) < 700 || return nothing
    end
    rhoL = exp(u[1])
    rhoV = exp(u[2])
    y = binary ? _logistic_pair(u[3]) : [1.0]
    all(v -> v > 0, y) || return nothing
    etaL = rhoL / _rho_scale(T, x, model)
    etaV = rhoV / _rho_scale(T, y, model)
    (0 < etaL < ETA_MAX && 0 < etaV < ETA_MAX) || return nothing
    l, mul = _chemical(T, rhoL, x, model)
    v, muv = _chemical(T, rhoV, y, model)
    all(isfinite, (l.P, v.P, l.Z, v.Z)) || return nothing
    all(isfinite, mul) || return nothing
    all(isfinite, muv) || return nothing
    f = Vector{Float64}(undef, length(x) + 1)
    f[1] = l.Z - exp(-gap) * v.Z
    for i in eachindex(x)
        f[i + 1] = log(x[i]) - log(y[i]) + gap + mul[i] - muv[i]
    end
    # Deflate the equal-density trivial solution.
    f ./= -expm1(-gap)
    all(isfinite, f) || return nothing
    return f
end

function _coexistence_newton(initial, T, x, model)
    u = copy(initial)
    f = _coexistence_residual(u, T, x, model)
    f === nothing && return nothing
    n = length(u)
    for iteration in 1:100
        maximum(abs.(f)) < 2.0e-10 && return u
        jac = zeros(n, n)
        for j in 1:n
            h = 1.0e-5
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            fp = _coexistence_residual(up, T, x, model)
            fm = _coexistence_residual(um, T, x, model)
            if fp !== nothing && fm !== nothing
                jac[:, j] .= (fp .- fm) ./ (2 * h)
            elseif fp !== nothing
                jac[:, j] .= (fp .- f) ./ h
            elseif fm !== nothing
                jac[:, j] .= (f .- fm) ./ h
            else
                return nothing
            end
        end
        all(isfinite, jac) || return nothing
        oldnorm = dot(f, f)
        accepted = false
        for damping in (0.0, 1.0e-6, 1.0e-3, 0.1)
            step = try
                if damping == 0
                    -(jac \ f)
                else
                    -((transpose(jac) * jac + damping * I) \
                      (transpose(jac) * f))
                end
            catch
                nothing
            end
            step === nothing && continue
            all(isfinite, step) || continue
            cap = max(1.0, abs(step[1]) / 0.7, abs(step[2]) / 1.5)
            n == 3 && (cap = max(cap, abs(step[3]) / 2.0))
            step ./= cap
            factor = 1.0
            for backtrack in 1:24
                trial = u .+ factor .* step
                ft = _coexistence_residual(trial, T, x, model)
                if ft !== nothing &&
                   dot(ft, ft) < oldnorm * (1 - 1.0e-4 * factor)
                    u = trial
                    f = ft
                    accepted = true
                    break
                end
                factor *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return maximum(abs.(f)) < 2.0e-9 ? u : nothing
end

function _verify_coexistence(u, T, x, model)
    rhoL = exp(u[1])
    rhoV = exp(u[2])
    rhoL > rhoV * 1.0001 || return nothing
    y = length(x) == 2 ? _logistic_pair(u[3]) : [1.0]
    l, mul = _chemical(T, rhoL, x, model)
    v, muv = _chemical(T, rhoV, y, model)
    P = (l.P + v.P) / 2
    (isfinite(P) && P > 0 && l.Z > 0 && v.Z > 0) || return nothing
    abs(l.P - v.P) <= max(1.0e-3, 3.0e-8 * P) || return nothing
    (_dpdrho(T, rhoL, x, model) > 0 &&
     _dpdrho(T, rhoV, y, model) > 0) || return nothing

    # Verify the intended liquid and vapor branches independently.
    rootsL = _density_roots(T, P, x, model)
    rootsV = _density_roots(T, P, y, model)
    (isempty(rootsL) || isempty(rootsV)) && return nothing
    abs(log(last(rootsL) / rhoL)) < 1.0e-5 || return nothing
    abs(log(first(rootsV) / rhoV)) < 1.0e-5 || return nothing
    rhoL = last(rootsL)
    rhoV = first(rootsV)
    rhoL > rhoV * 1.0001 || return nothing

    l, mul = _chemical(T, rhoL, x, model)
    v, muv = _chemical(T, rhoV, y, model)
    lnphiL = mul .- log(l.Z)
    lnphiV = muv .- log(v.Z)
    fugacity_error = log.(x) .+ lnphiL .- log.(y) .- lnphiV
    maximum(abs.(fugacity_error)) <= 5.0e-8 || return nothing
    pressure_error = max(abs(l.P - P), abs(v.P - P)) / P
    pressure_error <= max(3.0e-8, 1.0e-6 / P) || return nothing
    return (P_Pa=P, y_vapor=y,
            rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
            lnphi_liquid=lnphiL, lnphi_vapor=lnphiV,
            pressure_residual=pressure_error,
            log_fugacity_residual=fugacity_error,
            converged=true, message="Converged distinct vapor-liquid phases")
end

function _coexistence(T, x, model)
    binary = length(x) == 2
    scaleL = _rho_scale(T, x, model)
    # Cohesive-energy ordering only supplies initial guesses. The solved
    # equations always use every explicit component and interaction parameter.
    direction = binary && model.m[1] * model.epsilon[1] >
                          model.m[2] * model.epsilon[2] ? -1.0 : 1.0
    shifts = binary ? (3.0, 1.0, 5.0, -3.0, 0.0) : (0.0,)
    for shift in shifts
        w = binary ? log(x[1]) - log(x[2]) + direction * shift : 0.0
        y = binary ? _logistic_pair(w) : [1.0]
        scaleV = _rho_scale(T, y, model)
        for etaL in (0.42, 0.30, 0.54, 0.20)
            for etaV in (0.01, 0.05, 0.12, 0.001, 0.00001)
                rhoL = etaL * scaleL
                rhoV = etaV * scaleV
                rhoL > rhoV * 1.001 || continue
                initial = binary ? [log(rhoL), log(rhoV), w] :
                                   [log(rhoL), log(rhoV)]
                u = _coexistence_newton(initial, T, x, model)
                u === nothing && continue
                result = _verify_coexistence(u, T, x, model)
                result !== nothing && return result
            end
        end
    end
    return nothing
end