function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _logistic_pair(w)
    if w >= 0
        t = exp(-w)
        return [1/(1+t), t/(1+t)]
    else
        t = exp(w)
        return [t/(1+t), 1/(1+t)]
    end
end

# The equations use total chemical potentials modulo component-specific
# ideal-gas constants, which cancel between phases:
# log(rhoL*x_i) + muL_i^res/RT = log(rhoV*y_i) + muV_i^res/RT.
# Consequently intermediate Newton states may have negative pressure
# without requiring an undefined log(Z).
function _bubble_eval(u, T, x, p, cL)
    all(isfinite, u) || return nothing
    abs(u[3]) <= 70 || return nothing
    rL, rV = exp(u[1]), exp(u[2])
    isfinite(rL) && isfinite(rV) && rV > 0 && rL > rV*(1 + 1e-6) ||
        return nothing
    y = _logistic_pair(u[3])
    cV = _cache(T, y, p)
    eL, eV = rL*cL.q, rV*cV.q
    0 < eL < ETA_MAX && 0 < eV < ETA_MAX || return nothing

    aL, zL = _az(cL, eL)
    aV, zV = _az(cV, eV)
    all(isfinite, (aL, zL, aV, zV)) || return nothing
    muL = _mu(T, rL, x, p, cL)
    muV = _mu(T, rV, y, p, cV)
    PL = rL*R*T*zL
    PV = rV*R*T*zV
    f = [(PL - PV)/(rV*R*T),
         log(rL/rV) + log(x[1]/y[1]) + muL[1] - muV[1],
         log(rL/rV) + log(x[2]/y[2]) + muL[2] - muV[2]]
    all(isfinite, f) || return nothing
    return (f=f, PL=PL, PV=PV, rL=rL, rV=rV, y=y,
            eL=eL, eV=eV, cV=cV, muL=muL, muV=muV,
            zL=zL, zV=zV)
end

function _bubble_newton(T, x, p, cL, rL, rV, y1)
    0 < y1 < 1 || return nothing
    u = [log(rL), log(rV), log(y1/(1-y1))]
    current = _bubble_eval(u, T, x, p, cL)
    current === nothing && return nothing

    for iteration in 1:90
        f = current.f
        merit = maximum(abs.(f))
        if merit < 2e-9
            P = (current.PL + current.PV)/2
            if P > 0 && current.zL > 0 && current.zV > 0 &&
               current.rL > current.rV*(1 + 1e-3) &&
               _slope(cL, current.eL) > 0 &&
               _slope(current.cV, current.eV) > 0
                # Recheck the pressure and fugacity equations in the
                # conventional form used by callers.
                lpL = current.muL .- log(current.zL)
                lpV = current.muV .- log(current.zV)
                fugacity_error = maximum(abs.(log.(x) .+ lpL .-
                                             log.(current.y) .- lpV))
                pressure_error = abs(current.PL - current.PV)/P
                if fugacity_error < 2e-7 && pressure_error < 2e-7
                    yy = current.y ./ sum(current.y)
                    return (P_Pa=P, y_vapor=yy,
                            rho_liquid_mol_m3=current.rL,
                            rho_vapor_mol_m3=current.rV,
                            lnphi_liquid=lpL, lnphi_vapor=lpV,
                            fugacity_residual=fugacity_error,
                            pressure_residual=pressure_error,
                            iterations=iteration, converged=true)
                end
            end
            return nothing
        end

        jac = Matrix{Float64}(undef, 3, 3)
        h = 2e-5
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            plus = _bubble_eval(up, T, x, p, cL)
            minus = _bubble_eval(um, T, x, p, cL)
            if plus !== nothing && minus !== nothing
                jac[:, j] = (plus.f .- minus.f) ./ (2*h)
            elseif plus !== nothing
                jac[:, j] = (plus.f .- f) ./ h
            elseif minus !== nothing
                jac[:, j] = (f .- minus.f) ./ h
            else
                return nothing
            end
        end
        all(isfinite, jac) || return nothing
        step = try
            -(jac \ f)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        limiter = max(1.0, abs(step[1])/0.7, abs(step[2])/1.5, abs(step[3])/4)
        step ./= limiter

        accepted = false
        alpha = 1.0
        for _ in 1:25
            candidate_u = u .+ alpha .* step
            candidate = _bubble_eval(candidate_u, T, x, p, cL)
            if candidate !== nothing
                candidate_merit = maximum(abs.(candidate.f))
                if candidate_merit < merit*(1 - 1e-4*alpha) || candidate_merit < 2e-9
                    u, current = candidate_u, candidate
                    accepted = true
                    break
                end
            end
            alpha /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_seed(T, P, y, x, p, cL, bL, cV, bV)
    P > 0 || return nothing
    lr = _etas(cL, P, bL)
    vr = _etas(cV, P, bV)
    (isempty(lr) || isempty(vr)) && return nothing
    rL, rV = last(lr)/cL.q, first(vr)/cV.q
    rL > rV*(1 + 0.01) || return nothing
    return _bubble_newton(T, x, p, cL, rL, rV, y[1])
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point with explicit parameters. The liquid
composition is fixed; pressure, vapor composition, and both densities are
solved together. Pure-composition endpoints use pure-fluid saturation.

A failed search returns `converged=false` and NaN numerical outputs.
Invalid input raises an exception.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _vector(molar_mass_g_mol, 2, "molar_mass_g_mol"; positive=true)
    cL = _cache(T, x, p)
    bL = _branches(cL)
    isempty(bL) && return _bubble_failure("no stable liquid-density branch found")

    if x[1] == 0 || x[2] == 0
        sat = _saturation(cL, bL)
        sat === nothing && return _bubble_failure("no distinct pure-fluid saturation roots found")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.el/cL.q,
                rho_vapor_mol_m3=sat.ev/cL.q, converged=true)
    end

    # Obtain parameter-derived starting estimates. These are solved EOS
    # saturation pressures, not compound-specific correlations or tables.
    sats = Any[]
    for i in 1:2
        pp = (m=[p.m[i]], sigma=[p.sigma[i]], epsilon=[p.epsilon[i]],
              kij=zeros(1, 1))
        push!(sats, _saturation(_cache(T, [1.0], pp)))
    end

    yseeds = Float64[]
    if all(s -> s !== nothing, sats)
        P0 = x[1]*sats[1].P + x[2]*sats[2].P
        yy = [x[1]*sats[1].P/P0, x[2]*sats[2].P/P0]
        if 0 < yy[1] < 1 && 0 < yy[2] < 1
            cV = _cache(T, yy, p)
            result = _bubble_seed(T, P0, yy, x, p, cL, bL, cV, _branches(cV))
            result !== nothing && return result
            push!(yseeds, yy[1])
        end
    end

    # Enrichment estimate used only as a starting point.
    logs = [log(x[i]) - 3*p.m[i]*p.epsilon[i]/T for i in 1:2]
    weights = exp.(logs .- maximum(logs))
    push!(yseeds, weights[1]/sum(weights))
    append!(yseeds, [x[1], 0.5, 0.1, 0.9, 0.01, 0.99, 1e-6, 1-1e-6])
    yseeds = unique(clamp.(yseeds, 1e-12, 1-1e-12))

    liquid_branch = last(bL)
    for y1 in yseeds
        yy = [y1, 1-y1]
        cV = _cache(T, yy, p)
        bV = _branches(cV)
        isempty(bV) && continue
        vapor_branch = first(bV)
        lower = max(0.0, _pressure(cL, liquid_branch[1]),
                    _pressure(cV, vapor_branch[1]))
        upper = min(_pressure(cL, liquid_branch[2]),
                    _pressure(cV, vapor_branch[2]),
                    2*max(cL.scale, cV.scale))
        isfinite(upper) && upper > lower && upper > 0 || continue
        margin = max(upper*1e-10, lower*1e-9)
        lower += margin
        upper -= margin
        lower < upper || continue
        for fraction in (0.2, 0.65, 0.04, 0.005, 0.9, 0.0001)
            P0 = lower + fraction*(upper - lower)
            result = _bubble_seed(T, P0, yy, x, p, cL, bL, cV, bV)
            result !== nothing && return result
        end
    end
    return _bubble_failure("no distinct, mechanically stable bubble point converged")
end