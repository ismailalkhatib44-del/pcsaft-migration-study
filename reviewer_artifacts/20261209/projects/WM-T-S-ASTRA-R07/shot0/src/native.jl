function native_fields(s)
    return merge(s, (rho=s.rho_kg_m3, rho_MKSA=s.rho_kg_m3, P=s.P_Pa,
                     Psaft=s.P_Pa, T=s.T_K, ares=s.Ares_J_mol,
                     a_res=s.Ares_J_mol, ln_phi_k=s.lnphi,
                     hressRT=s.Hres_J_mol / (R * s.T_K)))
end

function pcsaft_PT(q::NamedTuple)
    T, P = positive(q.T_K, "T_K"), positive(q.P_Pa, "P_Pa")
    phase = phasecheck(get(q, :phase, "liquid"))
    c = native_context(q, T)
    iso = isotherm(T, c.p)
    rho, roots = select_density(iso, P, phase)
    if !isfinite(rho)
        return native_fields(failed_state(length(c.p.x), "no density root"; T=T, P=P))
    end
    s = state_at(T, P, rho, c.p, c.M; kij_at=c.kij_at)
    return native_fields(merge(s, (density_roots_mol_m3=roots,)))
end

Zandmu_pcsaft_PT(q::NamedTuple) = pcsaft_PT(q)

function pcsaft_rhoT(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    rhokg = positive(q.rho_kg_m3, "rho_kg_m3")
    phasecheck(get(q, :phase, "liquid"))
    c = native_context(q, T)
    rho = rhokg / (sum(c.p.x .* c.M) / 1000)
    densitycheck(T, rho, c.p)
    e = raw_eos(T, rho, c.p)
    # Negative-pressure homogeneous states remain accessible via P_pcsaft_rho.
    if e.Z <= 0
        chem = chemical(T, rho, c.p)
        f = failed_state(length(c.p.x), "Z <= 0: real log fugacity undefined"; T=T, P=e.P)
        s = merge(f, (rho_mol_m3=rho, rho_kg_m3=rhokg, eta=e.eta, Z=e.Z,
                      Ares_J_mol=R * T * e.a, muskT_k=chem.mu))
        return native_fields(s)
    end
    return native_fields(state_at(T, e.P, rho, c.p, c.M; kij_at=c.kij_at))
end

function P_pcsaft_rho(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    rhokg = positive(q.rho_kg_m3, "rho_kg_m3")
    c = native_context(q, T)
    rho = rhokg / (sum(c.p.x .* c.M) / 1000)
    densitycheck(T, rho, c.p)
    e = raw_eos(T, rho, c.p)
    chem = chemical(T, rho, c.p)
    return (converged=all(isfinite, (e.P, e.Z, e.a)) && all(isfinite, chem.mu),
            Psaft=e.P, P=e.P, Z=e.Z, muskT_k=chem.mu, ares=R*T*e.a,
            rho=rhokg, eta=e.eta)
end

function P_pcsaft_eta(q::NamedTuple)
    T, eta = positive(q.T_K, "T_K"), positive(q.eta, "eta")
    eta < ETA_MAX || throw(DomainError(eta, "packing fraction too large"))
    c = native_context(q, T)
    rhom = eta / packing_factor(T, c.p)
    rhokg = rhom * sum(c.p.x .* c.M) / 1000
    return P_pcsaft_rho(merge(q, (rho_kg_m3=rhokg,)))
end

function pcsaft_Prho(q::NamedTuple)
    P, rhokg = positive(q.P_Pa, "P_Pa"), positive(q.rho_kg_m3, "rho_kg_m3")
    phasecheck(get(q, :phase, "liquid"))
    c = native_context(q, 273.0)
    rho = rhokg / (sum(c.p.x .* c.M) / 1000)
    bounds = get(q, :T_bounds_K, (1.0, 5000.0))
    length(bounds) == 2 || throw(ArgumentError("T_bounds_K must contain two values"))
    lo, hi = positive(bounds[1], "lower T bound"), positive(bounds[2], "upper T bound")
    lo < hi || throw(ArgumentError("temperature bounds must increase"))
    guess = positive(get(q, :T_guess_K, 273.0), "T_guess_K")
    function fun(T)
        eta = packing_factor(T, c.p) * rho
        0 < eta < ETA_MAX || return NaN
        return raw_eos(T, rho, c.p; kij=c.kij_at(T)).P - P
    end
    grid = sort!(unique!(vcat(exp.(range(log(lo), log(hi), length=401)),
                             [clamp(guess, lo, hi)])))
    roots = Float64[]
    prev, fp = first(grid), fun(first(grid))
    for t in Iterators.drop(grid, 1)
        f = fun(t)
        if isfinite(f) && f == 0
            push!(roots, t)
        elseif isfinite(fp) && fp == 0
            push!(roots, prev)
        elseif isfinite(fp) && isfinite(f) && signbit(fp) != signbit(f)
            z = bisect_zero(fun, prev, t)
            isfinite(z) && push!(roots, z)
        end
        prev, fp = t, f
    end
    if isempty(roots)
        return native_fields(failed_state(length(c.p.x), "no temperature root in T_bounds_K"; P=P))
    end
    T = roots[argmin(abs.(log.(roots ./ guess)))]
    p = merge(c.p, (kij=c.kij_at(T),))
    s = state_at(T, P, rho, p, c.M; kij_at=c.kij_at)
    return native_fields(merge(s, (temperature_roots_K=sort!(unique!(roots)),)))
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    base = pcsaft_PT(q)
    base.converged || return (converged=false, alpha_V=NaN, message=base.message)
    left = pcsaft_PT(merge(q, (T_K=T*(1-1e-4),)))
    right = pcsaft_PT(merge(q, (T_K=T*(1+1e-4),)))
    if !(left.converged && right.converged)
        return (converged=false, alpha_V=NaN, message="temperature stencil failed")
    end
    a = -(right.rho - left.rho) / (2e-4 * T * base.rho)
    return (converged=isfinite(a), alpha_V=a, rho=base.rho,
            message="central fixed-pressure derivative, relative temperature step 1e-4")
end

function cpcv_ssound(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    base = pcsaft_PT(q)
    if !base.converged
        return (converged=false, rho=NaN, Cp=NaN, Cv=NaN, ssound=NaN, message=base.message)
    end
    c = native_context(q, T)
    rho, rhokg = base.rho_mol_m3, base.rho
    pd = 1e-3
    function ev(t, r)
        densitycheck(t, r, c.p)
        z = raw_eos(t, r, c.p; kij=c.kij_at(t))
        return (P=z.P, A=R * t * z.a)
    end
    a0 = ev(T, rho)
    am, ap = ev(T*(1-pd), rho), ev(T*(1+pd), rho)
    rm, rp = ev(T, rho*(1-pd)), ev(T, rho*(1+pd))
    aTT = (ap.A - 2a0.A + am.A) / (T*pd)^2
    dPdrhom = (rp.P - rm.P) / (2rho*pd)
    dPdT = (ap.P - am.P) / (2T*pd)
    kt = 1 / (rho * dPdrhom)
    alpha = kt * dPdT
    cp0 = sum(c.p.x[i] * cp0_value(c.names[i], T) for i in eachindex(c.names))
    cv = cp0 - R - T * aTT
    legacy = get(q, :legacy_mass_average, false)
    M = (legacy ? sum(c.M) / length(c.M) : sum(c.p.x .* c.M)) / 1000
    cp = cv + T * alpha^2 / kt / rhokg * M
    speed2 = cp / cv / kt / rhokg
    ok = all(isfinite, (cv, cp, kt, alpha, speed2)) && kt > 0 && cv > 0 && cp > 0 && speed2 > 0
    return (converged=ok, rho=rhokg, Cp=cp, Cv=cv,
            ssound=ok ? sqrt(speed2) : NaN, Cp0_idealgas=cp0,
            k_T=kt, alpha=alpha, legacy_mass_average=legacy,
            message=ok ? "source central differences" : "nonpositive or nonfinite response function")
end

function bubble_named(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    c = native_context(q, T)
    z = bubble_point(T, c.p.x, c.p.m, c.p.sigma, c.p.epsilon, c.M, c.p.kij;
                     initial_P_Pa=get(q, :initial_P_Pa, nothing),
                     initial_y=get(q, :initial_y, nothing))
    return merge(z, (P=z.P_Pa, x=copy(c.p.x), y=z.y_vapor))
end

function binary_diagram(q::NamedTuple)
    T = positive(get(q, :T_K, 110.0), "T_K")
    species = get(q, :species, ["N2", "CH4"])
    length(species) == 2 || throw(ArgumentError("binary diagram requires two species"))
    if haskey(q, :x_grid)
        xx = Float64.(collect(q.x_grid))
    else
        n = Int(get(q, :n_points, 3000))
        n >= 2 || throw(ArgumentError("n_points must be at least two"))
        xx = collect(range(0.0001, 0.999, length=n))[1:end-1]
    end
    all(t -> isfinite(t) && 0 <= t <= 1, xx) || throw(ArgumentError("invalid x_grid"))
    liquid = Float64[]
    vapor = Float64[]
    pressure = Float64[]
    lastP = nothing
    lasty = nothing
    for t in xx
        request = merge(q, (species=species, x=[t,1-t], T_K=T,
                            initial_P_Pa=lastP, initial_y=lasty))
        z = bubble_named(request)
        if !z.converged
            return (converged=false, x=liquid, y=vapor, P=pressure,
                    P_bar=pressure ./ 1e5, failed_x=t, message=z.message)
        end
        push!(liquid, t)
        push!(vapor, z.y[1])
        push!(pressure, z.P)
        lastP, lasty = z.P, z.y
    end
    return (converged=true, x=liquid, y=vapor, P=pressure,
            P_bar=pressure ./ 1e5, failed_x=NaN, message="completed binary diagram")
end

function pcsaft_demo(q::NamedTuple)
    request = merge(q, (species=["N2","CH4"], x=[0.2,0.8], T_K=90.0, P_Pa=1.5e5))
    vapor = pcsaft_PT(merge(request, (phase="vapor",)))
    liquid = pcsaft_PT(merge(request, (phase="liquid",)))
    if get(q, :dataset, "source") == "titan2021"
        three = merge(q, (species=["N2","CH4","C2H6"], x=[0.2,0.2,0.6],
                          T_K=90.0, P_Pa=1.5e5, phase="liquid"))
        ternary = pcsaft_PT(three)
        inverse = ternary.converged ?
            pcsaft_Prho(merge(three, (rho_kg_m3=ternary.rho,))) :
            (converged=false, message="ternary density solve failed")
        return (converged=vapor.converged && liquid.converged && ternary.converged && inverse.converged,
                vapor=vapor, liquid=liquid, ternary=ternary, inverse=inverse)
    end
    return (converged=vapor.converged && liquid.converged, vapor=vapor, liquid=liquid,
            ternary=(converged=false, message="C2H6 absent from source database; opt in to titan2021"))
end