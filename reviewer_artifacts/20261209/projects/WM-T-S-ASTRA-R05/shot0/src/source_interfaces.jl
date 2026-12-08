function native_state(s)
    return merge(s, (rho=s.rho_kg_m3, P=s.P_Pa, Psaft=s.P_Pa,
                     T=s.T_K, ares=s.Ares_J_mol, a_res=s.Ares_J_mol,
                     ln_phi_k=s.lnphi, ln_phi=s.lnphi,
                     hressRT=s.Hres_J_mol/(R*s.T_K)))
end

function pcsaft_PT(q::NamedTuple)
    positive(q.T_K, "T_K")
    positive(q.P_Pa, "P_Pa")
    phase = checkphase(q.phase; stable=false)
    x, model = named_parameters(q, q.T_K)
    s = solve_state(Float64(q.T_K), Float64(q.P_Pa), x, model, phase)
    result = native_state(s)
    # Optional reproduction of the source's incorrect enthalpy calculation:
    # differentiate DIMENSIONAL Ares along constant pressure, frozen kij.
    if get(q, :legacy_enthalpy, false) && s.converged
        dt = q.T_K * 1e-4
        lo = solve_state(q.T_K-dt, q.P_Pa, x, model, phase)
        hi = solve_state(q.T_K+dt, q.P_Pa, x, model, phase)
        ok = lo.converged && hi.converged
        legacy = ok ? -(hi.Ares_J_mol-lo.Ares_J_mol)/(2*dt*R)+s.Z-1 : NaN
        result = merge(result, (hressRT=legacy, converged=ok,
                                message=ok ? "legacy source enthalpy requested" : "legacy enthalpy failed"))
    end
    return result
end

function pcsaft_rhoT(q::NamedTuple)
    positive(q.T_K, "T_K")
    positive(q.rho_kg_m3, "rho_kg_m3")
    checkphase(q.phase; stable=false)
    x, model = named_parameters(q, q.T_K)
    rho = q.rho_kg_m3 / (sum(x .* model.mass)/1000)
    return native_state(thermo_at(Float64(q.T_K), Float64(rho), x, model))
end

P_pcsaft_rho(q::NamedTuple) = pcsaft_rhoT(merge((phase="liquid",), q))

function P_pcsaft_eta(q::NamedTuple)
    positive(q.T_K, "T_K")
    0 < q.eta < ETAMAX || throw(DomainError(q.eta, "invalid packing fraction"))
    x, model = named_parameters(q, q.T_K)
    rho = at_eta(q.eta, pack(q.T_K, x, model)).rho
    return native_state(thermo_at(Float64(q.T_K), Float64(rho), x, model))
end

Zandmu_pcsaft_PT(q::NamedTuple) = pcsaft_PT(q)
Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function pcsaft_Prho(q::NamedTuple)
    positive(q.P_Pa, "P_Pa")
    positive(q.rho_kg_m3, "rho_kg_m3")
    checkphase(q.phase; stable=false)
    interval = get(q, :T_bounds_K, (0.1, 1e6))
    length(interval) == 2 || throw(ArgumentError("T_bounds_K requires two endpoints"))
    positive(interval[1], "lower temperature bound")
    positive(interval[2], "upper temperature bound")
    interval[1] < interval[2] || throw(ArgumentError("temperature bounds must increase"))
    guess = Float64(get(q, :T_guess_K, 273.0))
    positive(guess, "T_guess_K")
    # Validate species/composition before the search. Every trial rebuilds kij(T).
    named_parameters(q, guess)
    function residual(T)
        x, model = named_parameters(q, T)
        rho = q.rho_kg_m3 / (sum(x .* model.mass)/1000)
        p = pack(T, x, model)
        eta = pi/6 * rho * NUMBER_PER_MOLAR_DENSITY * p.S[4]
        0 < eta < ETAMAX || return NaN
        return at_eta(eta, p).P / q.P_Pa - 1
    end
    grid = exp.(range(log(interval[1]), log(interval[2]), length=360))
    if interval[1] <= guess <= interval[2]
        push!(grid, guess)
        sort!(grid)
        unique!(grid)
    end
    solutions = Float64[]
    iterations = 0
    previousT, previousF = grid[1], residual(grid[1])
    for T in grid[2:end]
        f = residual(T)
        if isfinite(f) && abs(f) < 1e-10
            push!(solutions, T)
        elseif isfinite(f) && isfinite(previousF) && signbit(f) != signbit(previousF)
            root = bisect_zero(t -> residual(exp(t)), log(previousT), log(T))
            iterations += root.iterations
            root.converged && push!(solutions, exp(root.value))
        end
        previousT, previousF = T, f
    end
    if isempty(solutions)
        return native_state(failed_state(length(q.species), "no temperature root in T_bounds_K"))
    end
    T = solutions[argmin(abs.(log.(solutions ./ guess)))]
    x, model = named_parameters(q, T)
    rho = q.rho_kg_m3 / (sum(x .* model.mass)/1000)
    s = thermo_at(T, rho, x, model)
    return native_state(merge(s, (iterations=iterations, root_count=length(solutions),
                                  converged=s.converged && abs(residual(T)) < 1e-7)))
end

function alphaV(q::NamedTuple)
    T = Float64(q.T_K)
    positive(T, "T_K")
    mid = pcsaft_PT(merge(q, (legacy_enthalpy=false,)))
    lo = pcsaft_PT(merge(q, (T_K=T*(1-1e-4), legacy_enthalpy=false)))
    hi = pcsaft_PT(merge(q, (T_K=T*(1+1e-4), legacy_enthalpy=false)))
    ok = mid.converged && lo.converged && hi.converged
    alpha = ok ? -(hi.rho-lo.rho)/(2*T*1e-4*mid.rho) : NaN
    return (alpha_V=alpha, converged=ok && isfinite(alpha),
            message=ok ? "centered constant-pressure density derivative" : "density solve failed")
end

function named_pressure_energy(q, T, rho_mass)
    x, model = named_parameters(q, T)
    rho = rho_mass / (sum(x .* model.mass)/1000)
    v = checked_rho(T, rho, x, model)
    return (P=v.P, ares=R*T*v.a)
end

function cpcv_ssound(q::NamedTuple)
    # This preserves the source's finite-difference step and calibrated Cp0.
    state = pcsaft_PT(merge(q, (legacy_enthalpy=false,)))
    state.converged ||
        return (rho=NaN, Cp=NaN, Cv=NaN, ssound=NaN, converged=false, message=state.message)
    T, rho = Float64(q.T_K), state.rho
    dt, dr = 1e-3*T, 1e-3*rho
    center = named_pressure_energy(q, T, rho)
    tm = named_pressure_energy(q, T-dt, rho)
    tp = named_pressure_energy(q, T+dt, rho)
    rm = named_pressure_energy(q, T, rho-dr)
    rp = named_pressure_energy(q, T, rho+dr)
    aTT = (tp.ares-2*center.ares+tm.ares)/dt^2
    dPdrho = (rp.P-rm.P)/(2*dr)
    dPdT = (tp.P-tm.P)/(2*dt)
    x, model = named_parameters(q, T)
    cp0 = sum(x[i]*cp0_value(strip(String(q.species[i])), T) for i in eachindex(x))
    weighted = get(q, :correct_molar_mass, false)
    mass = weighted ? sum(x .* model.mass)/1000 : sum(model.mass)/(1000*length(x))
    if !(isfinite(dPdrho) && dPdrho > 0)
        return (rho=rho, Cp=NaN, Cv=NaN, ssound=NaN, converged=false,
                message="nonpositive isothermal pressure derivative")
    end
    kT = 1/(rho*dPdrho)
    alpha = kT*dPdT
    cv = cp0-R-T*aTT
    cp = cv + T*alpha^2/kT/rho*mass
    speed2 = cp/cv/kT/rho
    ok = all(isfinite, (cv, cp, speed2)) && cv > 0 && cp > 0 && speed2 > 0
    return (rho=rho, Cp=cp, Cv=cv, ssound=ok ? sqrt(speed2) : NaN,
            k_T=kT, alpha=alpha, Cp0_idealgas=cp0, converged=ok,
            message=ok ? (weighted ? "mole-weighted molar-mass correction" :
                          "source arithmetic mean molar mass retained") :
                         "calibrated heat capacity produces an invalid acoustic state")
end

function binary_N2CH4_demo(q::NamedTuple)
    T = Float64(get(q, :T_K, 110.0))
    positive(T, "T_K")
    species = get(q, :species, ["N2", "CH4"])
    strip.(String.(species)) == ["N2", "CH4"] ||
        throw(ArgumentError("this demo uses species order N2, CH4"))
    if haskey(q, :x)
        query = merge(q, (species=species,))
        x, model = named_parameters(query, T)
        initial = haskey(q, :P_Pa) ?
                  (Float64(q.P_Pa), Float64(get(q, :y1_guess, 0.99999))) : nothing
        b = bubble_impl(T, x, model; initial=initial)
        return merge(b, (x=x, y=b.y_vapor, P=b.P_Pa, P_bar=b.P_Pa/1e5))
    end
    count = Int(get(q, :N_N2, 3000))
    count >= 2 || throw(ArgumentError("N_N2 must be at least two"))
    # Preserve the source loop's exclusion of the final grid point.
    grid = collect(range(0.0001, 0.999, length=count))[1:end-1]
    xs, ys, pressures = Float64[], Float64[], Float64[]
    previous = (100.0, 0.99999)
    for xx in grid
        query = merge(q, (species=species, x=[xx, 1-xx]))
        x, model = named_parameters(query, T)
        b = bubble_impl(T, x, model; initial=previous)
        if !b.converged
            return (x=xs, y=ys, P=pressures, P_bar=pressures/1e5,
                    converged=false, failed_x=xx, message=b.message)
        end
        push!(xs, xx)
        push!(ys, b.y_vapor[1])
        push!(pressures, b.P_Pa)
        previous = (b.P_Pa, b.y_vapor[1])
    end
    return (x=xs, y=ys, P=pressures, P_bar=pressures/1e5,
            converged=true, failed_x=NaN, message="completed source composition grid")
end

function pcsaft_demo(q::NamedTuple)
    base = merge(q, (species=["N2","CH4"], x=[0.2,0.8], T_K=90.0, P_Pa=1.5e5))
    vapor = pcsaft_PT(merge(base, (phase="vapor",)))
    liquid = pcsaft_PT(merge(base, (phase="liquid",)))
    return (vapor=vapor, liquid=liquid,
            converged=vapor.converged && liquid.converged,
            omitted_example="N2/CH4/C2H6: C2H6 and its interaction rows are absent from the source database slice")
end