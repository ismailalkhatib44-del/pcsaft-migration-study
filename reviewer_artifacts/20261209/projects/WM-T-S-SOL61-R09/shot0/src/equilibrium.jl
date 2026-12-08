function _equilibrium_weights(x, lnratio)
    lw = [x[i] > 0 ? log(x[i]) + lnratio[i] : -Inf for i in eachindex(x)]
    shift = maximum(lw)
    isfinite(shift) || return (fill(NaN, length(x)), NaN)
    w = exp.(lw .- shift)
    sw = sum(w)
    return (w / sw, shift + log(sw))
end

function _bubble_at(T, P, p, ystart)
    nl = _branch_density(T, P, p, "liquid")
    isfinite(nl) || return nothing
    liquid = _state_at_density(T, nl, p)
    liquid.converged || return nothing
    y = _composition(ystart)
    vapor = liquid
    F = NaN
    inner_ok = false
    for iteration in 1:100
        vp = _recompose(p, y)
        nv = _branch_density(T, P, vp, "vapor")
        isfinite(nv) || return nothing
        vapor = _state_at_density(T, nv, vp)
        vapor.converged || return nothing
        ynext, F = _equilibrium_weights(p.x, liquid.lnphi - vapor.lnphi)
        all(isfinite, ynext) && isfinite(F) || return nothing
        if maximum(abs.(ynext - y)) < 2e-10
            y = ynext
            inner_ok = true
            break
        end
        y = (y + ynext) / 2
    end
    inner_ok || return nothing
    vp = _recompose(p, y)
    nv = _branch_density(T, P, vp, "vapor")
    isfinite(nv) || return nothing
    vapor = _state_at_density(T, nv, vp)
    vapor.converged || return nothing
    _, F = _equilibrium_weights(p.x, liquid.lnphi - vapor.lnphi)
    # A homogeneous solution of the fugacity equations is not a bubble point.
    distinct = liquid.rho_mol_m3 / vapor.rho_mol_m3 > 1.0001
    return (F = F, y = y, liquid = liquid, vapor = vapor, distinct = distinct)
end

function _bubble_failure(message)
    return (
        P_Pa = NaN, y_vapor = fill(NaN, 2),
        rho_liquid_mol_m3 = NaN, rho_vapor_mol_m3 = NaN,
        converged = false, message = message
    )
end

function _bubble_result(P, r)
    residual = maximum(abs.(r.liquid.lnphi + [
        z > 0 ? log(z) : -Inf for z in r.liquid.phi .* 0 .+ 1
    ]))
    # Use the actual species balances below; no log(0) is necessary.
    return (
        P_Pa = P, y_vapor = copy(r.y),
        rho_liquid_mol_m3 = r.liquid.rho_mol_m3,
        rho_vapor_mol_m3 = r.vapor.rho_mol_m3,
        converged = r.distinct && abs(r.F) < 1e-7,
        message = r.distinct && abs(r.F) < 1e-7 ? "ok" : "equilibrium residual too large"
    )
end

function _bubble(T, p; Pseed = nothing, yseed = nothing)
    length(p.x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    y0 = yseed === nothing ?
         _composition(p.x .* exp.(-p.energy ./ T) ./ sum(p.x .* exp.(-p.energy ./ T))) :
         _composition(yseed)
    volume_scale = Navo * 1e-30 * sum(p.x .* p.m .* p.sigma.^3)
    pressure_scale = R * T / volume_scale
    P0 = Pseed === nothing ? pressure_scale * 1e-3 : _positive(Pseed, "Pseed")
    lp = log(P0)
    y = y0
    # Successive pressure substitution: P_new = P * sum(x_i phiL_i / phiV_i).
    for iteration in 1:50
        P = exp(lp)
        r = _bubble_at(T, P, p, y)
        r === nothing && break
        r.distinct || break
        if abs(r.F) < 2e-9
            return _bubble_result(P, r)
        end
        y = r.y
        lp += clamp(r.F, -1.0, 1.0)
        isfinite(lp) && -30 < lp < log(pressure_scale * 20) || break
    end

    # Bracket the scalar bubble residual after converging vapor composition.
    lower = min(1e-4, pressure_scale * 1e-10)
    upper = pressure_scale * 10
    previous = nothing
    previous_lp = NaN
    y = y0
    for logP in range(log(lower), log(upper); length = 240)
        r = _bubble_at(T, exp(logP), p, y)
        if r === nothing || !r.distinct
            previous = nothing
            y = y0
            continue
        end
        y = r.y
        if abs(r.F) < 2e-9
            return _bubble_result(exp(logP), r)
        end
        if previous !== nothing && signbit(r.F) != signbit(previous.F)
            lo, hi = previous_lp, logP
            flo = previous.F
            ym = (previous.y + r.y) / 2
            for iteration in 1:80
                mid = (lo + hi) / 2
                rm = _bubble_at(T, exp(mid), p, ym)
                if rm === nothing || !rm.distinct
                    return _bubble_failure("two distinct phases were lost inside the bubble bracket")
                end
                ym = rm.y
                if abs(rm.F) < 2e-9
                    return _bubble_result(exp(mid), rm)
                end
                if signbit(rm.F) == signbit(flo)
                    lo, flo = mid, rm.F
                else
                    hi = mid
                end
            end
            return _bubble_failure("bubble pressure iteration limit")
        end
        previous, previous_lp = r, logP
    end
    return _bubble_failure("no distinct-phase binary bubble point found")
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    p = _parameters(x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    return _bubble(T, p)
end

function binary_equilibrium(q::NamedTuple)
    T = _positive(q.T_K, "T_K")
    p = _named_parameters(q, T)
    length(p.x) == 2 || throw(ArgumentError("binary equilibrium requires two species"))
    r = _bubble(T, p; Pseed = get(q, :P_Pa, nothing), yseed = get(q, :y, nothing))
    return merge(r, (
        P = r.P_Pa, y = r.y_vapor, x = copy(p.x),
        rho_L = r.rho_liquid_mol_m3 * sum(p.x .* p.mass),
        rho_V = r.rho_vapor_mol_m3 * sum(r.y_vapor .* p.mass)
    ))
end

function binary_diagram(q::NamedTuple)
    species = get(q, :species, ["N2", "CH4"])
    length(species) == 2 || throw(ArgumentError("binary_diagram requires two species"))
    T = _positive(get(q, :T_K, 110.0), "T_K")
    count = Int(get(q, :n_points, 3000))
    count >= 2 || throw(ArgumentError("n_points must be at least two"))
    grid = hasproperty(q, :x_grid) ? _vec(q.x_grid) :
           collect(range(0.0001, 0.999; length = count))[1:end-1]
    all(z -> isfinite(z) && 0 <= z <= 1, grid) ||
        throw(ArgumentError("x_grid values must lie in [0,1]"))
    ps, ys, xs = Float64[], Float64[], Float64[]
    seedP = get(q, :P_Pa, 100.0)
    seedy = get(q, :y, [0.99999, 0.00001])
    complete = true
    message = "ok"
    for x1 in grid
        query = merge(q, (species = species, T_K = T, x = [x1, 1 - x1],
                          P_Pa = seedP, y = seedy))
        r = binary_equilibrium(query)
        if !r.converged
            complete = false
            message = "sweep stopped at x1=$x1: " * r.message
            break
        end
        push!(xs, x1)
        push!(ys, r.y[1])
        push!(ps, r.P)
        seedP, seedy = r.P, r.y
    end
    return (x = xs, y = ys, P = ps, P_bar = ps / onebar_in_Pa,
            T = T, species = String.(species),
            converged = complete, message = message)
end

function write_binary_diagram(result, directory::AbstractString = ".")
    result.converged || throw(ArgumentError("refusing to label an incomplete diagram as complete"))
    mkpath(directory)
    paths = [joinpath(directory, "binary_diag_N2CH4_L.dat"),
             joinpath(directory, "binary_diag_N2CH4_V.dat")]
    for (path, fractions, label) in zip(paths, (result.x, result.y), ("x", "y"))
        open(path, "w") do io
            println(io, "# PC-SAFT-Titan Julia migration; Daniel Cordier source")
            println(io, "# Temperature: $(result.T) K")
            println(io, "# Species: ", join(result.species, " "))
            println(io, "# $(label)1    P (bar)")
            for i in eachindex(result.P_bar)
                @printf(io, "%15.7e%15.7e\n", fractions[i], result.P_bar[i])
            end
        end
    end
    return paths
end