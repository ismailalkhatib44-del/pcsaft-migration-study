# Included inside TitanPCSAFT.

# Pure-fluid saturation is also useful for binary initialization and for
# exact zero/one liquid-composition endpoints.
function _saturation(c::Context{Float64})
    branches = _branches(c)
    length(branches.intervals) >= 2 || return nothing
    vapor_interval = branches.intervals[1]
    liquid_interval = branches.intervals[end]
    pmin = max(0.0,
               _pressure_eta(c, vapor_interval[1]),
               _pressure_eta(c, liquid_interval[1]))
    pmax = min(_pressure_eta(c, vapor_interval[2]),
               _pressure_eta(c, liquid_interval[2]))
    (isfinite(pmin) && isfinite(pmax) && pmax > pmin && pmax > 0) ||
        return nothing
    margin = 1.0e-9 * (pmax - pmin)
    high = pmax - margin
    low = pmin > 0 ? pmin + margin : max(high * 1.0e-14, floatmin(Float64))
    0 < low < high || return nothing

    function difference(logp)
        p = exp(logp)
        roots = _density_roots(branches, p)
        length(roots) >= 2 ||
            throw(CalculationError("distinct saturation roots disappeared"))
        ev, el = roots[1], roots[end]
        av, zv = _az(c, ev)
        al, zl = _az(c, el)
        # The ideal-density contribution replaces log(Zl/Zv), avoiding
        # catastrophic cancellation in a low-pressure liquid.
        return al + zl - av - zv + log(el / ev)
    end

    loglo, loghi = log(low), log(high)
    flo, fhi = difference(loglo), difference(loghi)
    if pmin == 0
        for unused in 1:12
            (flo >= 0 || loglo < -660) && break
            loglo -= 20
            flo = difference(loglo)
        end
    end
    (isfinite(flo) && isfinite(fhi)) || return nothing
    if flo != 0 && fhi != 0 && signbit(flo) == signbit(fhi)
        return nothing
    end
    q = _bisect(difference, loglo, loghi)
    P = exp(q)
    roots = _density_roots(branches, P)
    length(roots) >= 2 || return nothing
    rhol = roots[end] / c.etafactor
    rhov = roots[1] / c.etafactor
    (rhol > rhov * (1 + 1.0e-4) && abs(difference(q)) < 2.0e-8) ||
        return nothing
    return (P=P, rhol=rhol, rhov=rhov)
end

function _pure_model(model::Model, i)
    return _model([model.m[i]], [model.sigma[i]], [model.epsilon[i]],
                  zeros(1, 1))
end

_logsum2(a, b) = max(a, b) + log1p(exp(-abs(a - b)))

function _logit_composition(z::Float64)
    if z >= 0
        y2 = 1 / (1 + exp(z))
        return [1 - y2, y2]
    else
        y1 = 1 / (1 + exp(-z))
        return [y1, 1 - y1]
    end
end

function _bubble_eval(model::Model, T::Float64, x::Vector{Float64},
                      liquid_branches::DensityBranches, q::Float64, z::Float64)
    (isfinite(q) && isfinite(z) && -690 < q < 690 && abs(z) < 650) ||
        throw(CalculationError("bubble iterate left the numerical domain"))
    P = exp(q)
    y = _logit_composition(z)
    all(t -> t > 0, y) ||
        throw(CalculationError("bubble vapor composition reached a numerical endpoint"))
    cl = liquid_branches.context
    el = _density_roots(liquid_branches, P)[end]
    cv = _check_context(_context(model, T, y))
    vapor_branches = _branches(cv)
    ev = _density_roots(vapor_branches, P)[1]
    lnl = _lnphi_at_pressure(model, T, x, cl, el, P)
    lnv = _lnphi_at_pressure(model, T, y, cv, ev, P)
    F = log.(x) .+ lnl .- log.(y) .- lnv
    all(isfinite, F) ||
        throw(CalculationError("nonfinite bubble fugacity residual"))
    rhol = el / cl.etafactor
    rhov = ev / cv.etafactor
    return (F=F, P=P, y=y, rhol=rhol, rhov=rhov,
            distinct=rhol > rhov * (1 + 1.0e-4))
end

function _try_bubble_eval(model, T, x, branches, q, z)
    try
        return _bubble_eval(model, T, x, branches, q, z)
    catch err
        if err isa CalculationError || err isa DomainError || err isa OverflowError
            return nothing
        end
        rethrow()
    end
end

function _bubble_result(s, iterations)
    return (P_Pa=s.P,
            y_vapor=s.y,
            rho_liquid_mol_m3=s.rhol,
            rho_vapor_mol_m3=s.rhov,
            log_fugacity_residual=s.F,
            iterations=iterations,
            converged=true)
end

# A damped two-variable Newton solve in log-pressure and vapor log-odds.
# Every function evaluation solves and verifies both homogeneous density roots.
# A homogeneous y=x solution with coalesced densities is never accepted.
function _solve_bubble_seed(model, T, x, liquid_branches, q0, z0)
    q = Float64(q0)
    z = Float64(z0)
    current = _try_bubble_eval(model, T, x, liquid_branches, q, z)
    (current !== nothing && current.distinct) || return nothing
    for iteration in 1:75
        f1, f2 = current.F
        if max(abs(f1), abs(f2)) < 5.0e-9
            return _bubble_result(current, iteration)
        end
        merit = f1^2 + f2^2
        h = 2.0e-4

        qp = _try_bubble_eval(model, T, x, liquid_branches, q + h, z)
        qm = _try_bubble_eval(model, T, x, liquid_branches, q - h, z)
        zp = _try_bubble_eval(model, T, x, liquid_branches, q, z + h)
        zm = _try_bubble_eval(model, T, x, liquid_branches, q, z - h)

        # Central differences where possible, otherwise one-sided.
        jq = if qp !== nothing && qm !== nothing
            (qp.F .- qm.F) ./ (2 * h)
        elseif qp !== nothing
            (qp.F .- current.F) ./ h
        elseif qm !== nothing
            (current.F .- qm.F) ./ h
        else
            nothing
        end
        jz = if zp !== nothing && zm !== nothing
            (zp.F .- zm.F) ./ (2 * h)
        elseif zp !== nothing
            (zp.F .- current.F) ./ h
        elseif zm !== nothing
            (current.F .- zm.F) ./ h
        else
            nothing
        end

        directions = Tuple{Float64,Float64}[]
        if jq !== nothing && jz !== nothing
            determinant = jq[1] * jz[2] - jq[2] * jz[1]
            if isfinite(determinant) && abs(determinant) > 1.0e-13
                dq = (-f1 * jz[2] + f2 * jz[1]) / determinant
                dz = (-jq[1] * f2 + jq[2] * f1) / determinant
                if isfinite(dq) && isfinite(dz)
                    push!(directions, (dq, dz))
                end
            end
        end

        # Successive fugacity substitution supplies a useful fallback.
        raw1 = log(current.y[1]) + f1
        raw2 = log(current.y[2]) + f2
        push!(directions, (_logsum2(raw1, raw2), f1 - f2))
        if jq !== nothing && jz !== nothing
            push!(directions, (-(jq[1] * f1 + jq[2] * f2),
                               -(jz[1] * f1 + jz[2] * f2)))
        end

        accepted = false
        for direction in directions
            dq, dz = direction
            (isfinite(dq) && isfinite(dz)) || continue
            scale = min(1.0, 1.5 / max(abs(dq), 1.0e-30),
                        3.0 / max(abs(dz), 1.0e-30))
            dq *= scale
            dz *= scale
            alpha = 1.0
            for unused in 1:19
                trial = _try_bubble_eval(model, T, x, liquid_branches,
                                         q + alpha * dq, z + alpha * dz)
                if trial !== nothing && trial.distinct
                    new_merit = sum(abs2, trial.F)
                    if new_merit < merit * (1 - 1.0e-4 * alpha)
                        q += alpha * dq
                        z += alpha * dz
                        current = trial
                        accepted = true
                        break
                    end
                end
                alpha /= 2
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(message)
    return (P_Pa=NaN,
            y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            log_fugacity_residual=[NaN, NaN],
            iterations=0,
            converged=false,
            message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary bubble point from explicit component parameters.
The solver enforces equality of component fugacities at a common pressure.
Pure liquid-composition endpoints are handled by pure-fluid saturation.

Returns P_Pa, y_vapor, rho_liquid_mol_m3, rho_vapor_mol_m3 and converged.
Nonconvergence or absence of a resolved two-phase solution returns
converged=false and NaN physical outputs. Invalid inputs raise ArgumentError.

Coalescing phase densities with relative separation below 1e-4 are excluded;
a critical-point calculation is outside this interface.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    length(model.m) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0 || x[2] == 0
        i = x[1] == 0 ? 2 : 1
        pure = _pure_model(model, i)
        sat = try
            _saturation(_check_context(_context(pure, T, [1.0])))
        catch err
            if err isa CalculationError || err isa DomainError || err isa OverflowError
                nothing
            else
                rethrow()
            end
        end
        sat === nothing &&
            return _bubble_failure("no distinct pure-fluid saturation solution at this temperature")
        return (P_Pa=sat.P,
                y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhol,
                rho_vapor_mol_m3=sat.rhov,
                log_fugacity_residual=[0.0, 0.0],
                iterations=0,
                converged=true)
    end

    cl = _check_context(_context(model, T, x))
    liquid_branches = try
        _branches(cl)
    catch err
        if err isa CalculationError
            return _bubble_failure(err.message)
        end
        rethrow()
    end

    seeds = Tuple{Float64,Float64}[]
    function add_seed(q, z)
        if isfinite(q) && isfinite(z) && -680 < q < 680 && abs(z) < 640
            for old in seeds
                if abs(q - old[1]) < 1.0e-5 && abs(z - old[2]) < 1.0e-5
                    return
                end
            end
            push!(seeds, (Float64(q), Float64(z)))
        end
        return
    end

    # Low-pressure liquid fugacities provide a parameterized volatility
    # estimate, including nonideal liquid mixing and arbitrary kij.
    pressure_scale = R * T / cl.etafactor
    minimum_liquid_pressure =
        max(0.0, _pressure_eta(cl, liquid_branches.intervals[end][1]))
    reference_pressure = max(pressure_scale * 1.0e-6,
                             minimum_liquid_pressure * 1.02,
                             1.0e-12)

    function liquid_seed(P)
        try
            el = _density_roots(liquid_branches, P)[end]
            lp = _lnphi_at_pressure(model, T, x, cl, el, P)
            u1 = log(x[1]) + log(P) + lp[1]
            u2 = log(x[2]) + log(P) + lp[2]
            q = _logsum2(u1, u2)
            z = u1 - u2
            add_seed(q, z)
            add_seed(log(P), z)
            return q, z
        catch err
            if err isa CalculationError || err isa DomainError || err isa OverflowError
                return nothing
            end
            rethrow()
        end
    end

    first_seed = liquid_seed(reference_pressure)
    # Try the physically motivated estimate immediately.
    for seed in copy(seeds)
        result = _solve_bubble_seed(model, T, x, liquid_branches, seed[1], seed[2])
        result !== nothing && return result
    end

    # Pure saturation is calculated from this same EOS, never from a database
    # or a corresponding-states correlation.
    pure_sat = Vector{Any}(undef, 2)
    for i in 1:2
        pm = _pure_model(model, i)
        pure_sat[i] = try
            _saturation(_check_context(_context(pm, T, [1.0])))
        catch err
            if err isa CalculationError || err isa DomainError || err isa OverflowError
                nothing
            else
                rethrow()
            end
        end
    end
    if pure_sat[1] !== nothing && pure_sat[2] !== nothing
        u1 = log(x[1]) + log(pure_sat[1].P)
        u2 = log(x[2]) + log(pure_sat[2].P)
        add_seed(_logsum2(u1, u2), u1 - u2)
    end

    if first_seed !== nothing
        q, z = first_seed
        for shift in (-2.3, -0.7, 0.7, 2.3)
            add_seed(q + shift, z)
        end
        add_seed(q, z - 3)
        add_seed(q, z + 3)
    end

    zx = log(x[1]) - log(x[2])
    for fraction in (1.0e-5, 1.0e-3, 0.01, 0.05, 0.2, 0.6)
        p = max(fraction * pressure_scale, minimum_liquid_pressure * 1.01, 1.0e-12)
        candidate = liquid_seed(p)
        if candidate !== nothing
            q, z = candidate
            add_seed(q, z - 2)
            add_seed(q, z + 2)
        end
        add_seed(log(p), zx - 4)
        add_seed(log(p), zx + 4)
    end

    for seed in seeds
        result = _solve_bubble_seed(model, T, x, liquid_branches, seed[1], seed[2])
        result !== nothing && return result
    end
    return _bubble_failure(
        "no converged, distinct liquid-vapor solution found; the state may be outside the bubble envelope or too close to criticality")
end