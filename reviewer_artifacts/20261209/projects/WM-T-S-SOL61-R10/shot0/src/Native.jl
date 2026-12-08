const DEFAULT_COMPOUND_FILE = joinpath(@__DIR__, "..", "DATABASE_PCSAFT",
    "COMPOUNDS_DATA_PC-SAFT_withASSO.data")
const DEFAULT_INTERACTION_FILE = joinpath(@__DIR__, "..", "DATABASE_PCSAFT",
    "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data")

function read_database_files(compound_file, interaction_file)
    compounds = NamedTuple[]
    interactions = NamedTuple[]
    names = Set{String}()
    pairs = Set{Tuple{String,String}}()
    for line in readlines(compound_file)
        line = strip(line)
        (isempty(line) || startswith(line, "#")) && continue
        tokens = split(line)
        length(tokens) >= 5 || throw(ArgumentError("malformed compound database row"))
        name = String(tokens[1])
        name in names && throw(ArgumentError("duplicate compound $name"))
        push!(names, name)
        M, m, sig, eps = parse.(Float64, tokens[2:5])
        all(isfinite, (M, m, sig, eps)) && M > 0 && m > 0 && sig > 0 && eps >= 0 ||
            throw(ArgumentError("invalid compound parameters for $name"))
        assoc = 0
        ae = 0.0
        av = 0.0
        refstart = 6
        if length(tokens) >= 8 && tryparse(Int, tokens[6]) !== nothing &&
           tryparse(Float64, tokens[7]) !== nothing &&
           tryparse(Float64, tokens[8]) !== nothing
            assoc = parse(Int, tokens[6])
            ae = parse(Float64, tokens[7])
            av = parse(Float64, tokens[8])
            refstart = 9
        end
        ref = refstart <= length(tokens) ? join(tokens[refstart:end], " ") : ""
        push!(compounds, (name=name, molmass=M, numseg=m, segdiam=sig,
                          segenerg=eps, assoflag=assoc, assenerg=ae, assvol=av, ref=ref))
    end
    isempty(compounds) && throw(ArgumentError("empty compound database"))
    for line in readlines(interaction_file)
        line = strip(line)
        (isempty(line) || startswith(line, "#")) && continue
        tokens = split(line)
        length(tokens) >= 4 || throw(ArgumentError("malformed interaction database row"))
        n1, n2 = String(tokens[1]), String(tokens[2])
        n1 != n2 || throw(ArgumentError("self-interactions must be implicit zero diagonals"))
        pair = n1 < n2 ? (n1, n2) : (n2, n1)
        pair in pairs && throw(ArgumentError("duplicate interaction pair $pair"))
        push!(pairs, pair)
        a, b = parse.(Float64, tokens[3:4])
        isfinite(a) && isfinite(b) || throw(ArgumentError("nonfinite interaction coefficients"))
        ref = length(tokens) >= 5 ? join(tokens[5:end], " ") : ""
        push!(interactions, (name1=n1, name2=n2, a=a, b=b, ref=ref))
    end
    (compdatabase=compounds, compdatabase_interac=interactions, converged=true)
end

function read_database_pcsaft(q::NamedTuple)
    read_database_files(option(q, :compound_file, DEFAULT_COMPOUND_FILE),
                        option(q, :interaction_file, DEFAULT_INTERACTION_FILE))
end

const DEFAULT_DATABASE = read_database_files(DEFAULT_COMPOUND_FILE, DEFAULT_INTERACTION_FILE)

function query_database(q)
    if haskey(q, :database)
        return q.database
    elseif haskey(q, :compound_file) || haskey(q, :interaction_file)
        return read_database_pcsaft(q)
    end
    DEFAULT_DATABASE
end

function species_rows(q)
    db = query_database(q)
    names = strip.(String.(collect(q.species)))
    ! source pair lookup cannot distinguish duplicate names
    ! and does not define an interaction row for identical names.
    ! Reject these explicitly in the name-based layer.
    length(names) > 0 || throw(ArgumentError("at least one species is required"))
    length(unique(names)) == length(names) ||
        throw(ArgumentError("duplicate names in a source species list"))
    rows = NamedTuple[]
    for name in names
        index = findfirst(row -> row.name == name, db.compdatabase)
        index === nothing && throw(ArgumentError("species $name is absent from the selected database"))
        push!(rows, db.compdatabase[index])
    end
    rows, db
end

function extract_species_prop(q::NamedTuple)
    rows, db = species_rows(q)
    props = [merge(row, (x=-99.0, assoflag=-99, assenerg=-99.0, assvol=-99.0))
             for row in rows]
    (species_prop=props, converged=true)
end

function native_model(q)
    rows, db = species_rows(q)
    if any(row -> row.assoflag != 0, rows) &&
       !option(q, :allow_nonassociating_projection, false)
        throw(ArgumentError("association is unfinished in the supplied implementation; an explicit nonassociating projection is required"))
    end
    n = length(rows)
    aa, bb = zeros(n, n), zeros(n, n)
    for i in 1:n, j in (i + 1):n
        index = findfirst(db.compdatabase_interac) do pair
            (pair.name1 == rows[i].name && pair.name2 == rows[j].name) ||
            (pair.name2 == rows[i].name && pair.name1 == rows[j].name)
        end
        index === nothing &&
            throw(ArgumentError("missing interaction pair $(rows[i].name)/$(rows[j].name)"))
        pair = db.compdatabase_interac[index]
        aa[i, j] = aa[j, i] = pair.a
        bb[i, j] = bb[j, i] = pair.b
    end
    p = model([r.numseg for r in rows], [r.segdiam for r in rows],
              [r.segenerg for r in rows], [1000 * r.molmass for r in rows],
              aa; b=bb, Re=R_source, Rp=kB_source * Navo)
    xx = composition(q.x, n)
    p, xx
end

function native_phase(q)
    phase = String(option(q, :phase, "liquid"))
    phase == "L" && return "liquid"
    phase == "V" && return "vapor"
    phase in ("liquid", "vapor") ||
        throw(ArgumentError("source phase must be liquid or vapor"))
    phase
end

function native_fields(r)
    merge(r, (rho=r.rho_kg_m3, rho_MKSA=r.rho_kg_m3,
              P=r.P_Pa, Psaft=r.P_Pa, T=r.T_K,
              ares=r.Ares_J_mol, a_res=r.Ares_J_mol,
              ln_phi_k=r.lnphi, ln_phi=r.lnphi))
end

function native_PT_base(q)
    T = positive(q.T_K, "T_K")
    P = positive(q.P_Pa, "P_Pa")
    phase = native_phase(q)
    p, x = native_model(q)
    native_fields(state_model(T, P, x, p, phase))
end

function freeze_interactions(p::Model, T)
    Model(copy(p.m), copy(p.sigma), copy(p.epsilon), copy(p.M),
          p.a + p.b * (1e-4 * T), zeros(size(p.b)), p.Re, p.Rp)
end

function pcsaft_PT(q::NamedTuple)
    r = native_PT_base(q)
    p, x = native_model(q)
    fixed = freeze_interactions(p, r.T)
    pd = 1e-4
    T1, T2 = r.T * (1 - pd), r.T * (1 + pd)
    a1 = state_model(T1, q.P_Pa, x, fixed, native_phase(q)).Ares_J_mol
    a2 = state_model(T2, q.P_Pa, x, fixed, native_phase(q)).Ares_J_mol
    # Preserve the native optional output exactly in its documented source
    # computation. It is not the correct thermodynamic residual enthalpy.
    legacy_h = -(a2 - a1) / (T2 - T1) / p.Re + r.Z - 1
    merge(r, (hressRT=legacy_h,
              hressRT_thermodynamic=r.Hres_J_mol / (p.Re * r.T)))
end

Zandmu_pcsaft_PT(q::NamedTuple) = native_PT_base(q)

function native_rhoT_base(q)
    T = positive(q.T_K, "T_K")
    rho = positive(q.rho_kg_m3, "rho_kg_m3")
    p, x = native_model(q)
    c = rho / sum(x .* p.M)
    native_fields(full_density(T, c, x, p))
end

function pcsaft_rhoT(q::NamedTuple)
    native_phase(q)
    native_rhoT_base(q)
end
P_pcsaft_rho(q::NamedTuple) = native_rhoT_base(q)

function P_pcsaft_eta(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    eta = positive(q.eta, "eta")
    eta < ETA_MAX || throw(DomainError(eta, "packing fraction exceeds close packing"))
    p, x = native_model(q)
    c = 6 * eta / (pi * diameter_moment(T, x, p) * Navo * 1e-30)
    native_fields(full_density(T, c, x, p))
end

function temperature_root(P, c, x, p; guess=273.0, bounds=(1e-4, 1e7))
    low, high = positive(bounds[1], "lower temperature bound"),
                positive(bounds[2], "upper temperature bound")
    low < high || throw(ArgumentError("temperature bounds must increase"))
    function residual(T)
        try
            raw_density(T, c, x, p).P - P
        catch e
            (e isa DomainError || e isa ConvergenceError) || rethrow()
            NaN
        end
    end
    T = clamp(positive(guess, "T_guess_K"), low, high)
    for iteration in 1:50
        f = residual(T)
        isfinite(f) || break
        abs(f) <= max(1e-5, 1e-9 * P) && return T
        h = T * 1e-5
        slope = (residual(T + h) - residual(T - h)) / (2 * h)
        isfinite(slope) && slope != 0 || break
        delta = -f / slope
        accepted = false
        for ls in 0:20
            trial = T + (0.5^ls) * delta
            low <= trial <= high || continue
            ft = residual(trial)
            if isfinite(ft) && abs(ft) < abs(f)
                T = trial
                accepted = true
                break
            end
        end
        accepted || break
    end
    brackets = Tuple{Float64,Float64}[]
    grid = exp.(collect(range(log(low), log(high), length=400)))
    a = first(grid)
    fa = residual(a)
    for b in grid[2:end]
        fb = residual(b)
        if isfinite(fa) && isfinite(fb) && fa * fb <= 0
            push!(brackets, (a, b))
        end
        a, fa = b, fb
    end
    isempty(brackets) && throw(ConvergenceError("no temperature root in configured search bounds"))
    scores = [abs(log(sqrt(a * b) / guess)) for (a, b) in brackets]
    a, b = brackets[argmin(scores)]
    fa = residual(a)
    for iteration in 1:120
        T = (a + b) / 2
        f = residual(T)
        abs(f) <= max(1e-5, 1e-9 * P) && return T
        if fa * f <= 0
            b = T
        else
            a = T
            fa = f
        end
    end
    throw(ConvergenceError("temperature inversion did not converge"))
end

function pcsaft_Prho(q::NamedTuple)
    native_phase(q)
    P = positive(q.P_Pa, "P_Pa")
    rho = positive(q.rho_kg_m3, "rho_kg_m3")
    p, x = native_model(q)
    c = rho / sum(x .* p.M)
    T = temperature_root(P, c, x, p;
        guess=option(q, :T_guess_K, 273.0),
        bounds=option(q, :T_bounds_K, (1e-4, 1e7)))
    r = native_fields(full_density(T, c, x, p))
    merge(r, (pressure_residual_Pa=r.P - P, status="converged"))
end
Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    r = native_PT_base(q)
    pd = 1e-4
    T1, T2 = r.T * (1 - pd), r.T * (1 + pd)
    r1 = native_PT_base(merge(q, (T_K=T1,)))
    r2 = native_PT_base(merge(q, (T_K=T2,)))
    alpha = -(r2.rho - r1.rho) / ((T2 - T1) * r.rho)
    (alpha_V=alpha, rho=r.rho, converged=isfinite(alpha))
end

function cpcv_ssound(q::NamedTuple)
    r = native_PT_base(q)
    p, x = native_model(q)
    names = strip.(String.(collect(q.species)))
    T, c, rho = r.T, r.rho_mol_m3, r.rho
    pd = 1e-3
    dt = T * pd
    dc = c * pd
    a0 = raw_density(T, c, x, p).a * p.Re * T
    a1 = raw_density(T - dt, c, x, p).a * p.Re * (T - dt)
    a2 = raw_density(T + dt, c, x, p).a * p.Re * (T + dt)
    aTT = (a2 - 2 * a0 + a1) / dt^2
    P1 = raw_density(T, c - dc, x, p).P
    P2 = raw_density(T, c + dc, x, p).P
    # c*dP/dc equals rho*dP/drho at fixed composition.
    kT = 1 / (c * (P2 - P1) / (2 * dc))
    PT1 = raw_density(T - dt, c, x, p).P
    PT2 = raw_density(T + dt, c, x, p).P
    alpha = kT * (PT2 - PT1) / (2 * dt)
    Cp0 = sum(x[i] * cp0_source(names[i], T) for i in eachindex(x))
    Cv = Cp0 - p.Re - T * aTT
    arithmetic_mass = sum(p.M) / length(p.M)
    molar_mass = sum(x .* p.M)
    correction = T * alpha^2 / (kT * rho)
    Cp_source = Cv + correction * arithmetic_mass
    Cp_mole_weighted = Cv + correction * molar_mass
    corrected = option(q, :correct_molar_mass, false)
    Cp = corrected ? Cp_mole_weighted : Cp_source
    valid = isfinite(Cp) && isfinite(Cv) && isfinite(kT) &&
            Cp > 0 && Cv > 0 && kT > 0
    sound = valid ? sqrt(Cp / (Cv * kT * rho)) : NaN
    (rho=rho, Cp=Cp, Cv=Cv, ssound=sound, Cp0_idealgas=Cp0,
     Cp_source=Cp_source, Cp_mole_weighted=Cp_mole_weighted,
     k_T=kT, alpha=alpha, converged=valid,
     status=valid ? "evaluated" : "nonpositive capacity or isothermal stiffness")
end

function paper_titan_database(q::NamedTuple)
    compounds = copy(DEFAULT_DATABASE.compdatabase)
    push!(compounds, (name="C2H6", molmass=30.0690e-3, numseg=1.6114,
                     segdiam=3.5245, segenerg=190.9926, assoflag=0,
                     assenerg=0.0, assvol=0.0,
                     ref="Cordier et al. 2021 Table 1 and page 4; explicit paper augmentation"))
    pairs = copy(DEFAULT_DATABASE.compdatabase_interac)
    push!(pairs, (name1="N2", name2="C2H6", a=0.07, b=0.0,
                  ref="Cordier et al. 2021 page 4"))
    push!(pairs, (name1="CH4", name2="C2H6", a=0.0, b=0.0,
                  ref="Cordier et al. 2021 page 4"))
    (compdatabase=compounds, compdatabase_interac=pairs, converged=true)
end

function native_bubble_point(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    p, x = native_model(q)
    r = bubble_model(T, x, p; initial=option(q, :initial, nothing))
    if !r.converged
        return merge(r, (P=NaN, P_bar=NaN, x=x, y=r.y_vapor,
                          rho_L=NaN, rho_V=NaN))
    end
    merge(r, (P=r.P_Pa, P_bar=r.P_Pa / onebar_in_Pa,
              x=x, y=r.y_vapor,
              rho_L=r.rho_liquid_mol_m3 * sum(x .* p.M),
              rho_V=r.rho_vapor_mol_m3 * sum(r.y_vapor .* p.M)))
end

function binary_N2CH4_demo(q::NamedTuple)
    species = option(q, :species, ["N2", "CH4"])
    collect(species) == ["N2", "CH4"] ||
        throw(ArgumentError("the source diagram demo has component order N2, CH4"))
    T = positive(option(q, :T_K, 110.0), "T_K")
    xmin = Float64(option(q, :x_min, 0.0001))
    xmax = Float64(option(q, :x_max, 0.999))
    n = Int(option(q, :N_N2, 3000))
    0 < xmin < xmax < 1 && n >= 2 || throw(ArgumentError("invalid diagram grid"))
    delta = (xmax - xmin) / (n - 1)
    xx, yy, pp = Float64[], Float64[], Float64[]
    initial = (100.0, [0.99999, 0.00001])
    failed = 0
    for i in 1:(n - 1)
        x1 = xmin + (i - 1) * delta
        qi = merge(q, (species=species, x=[x1, 1 - x1], T_K=T, initial=initial))
        r = native_bubble_point(qi)
        if !r.converged
            failed = i
            break
        end
        push!(xx, x1)
        push!(yy, r.y[1])
        push!(pp, r.P_bar)
        initial = (r.P, r.y)
    end
    if option(q, :write_files, false)
        directory = String(option(q, :output_directory, "."))
        mkpath(directory)
        for (name, fractions, label) in
            (("binary_diag_N2CH4_L.dat", xx, "xN2 (liq)"),
             ("binary_diag_N2CH4_V.dat", yy, "yN2 (vap)"))
            open(joinpath(directory, name), "w") do io
                println(io, "# PC-SAFT-Titan Julia migration; Daniel Cordier source")
                println(io, "# Temperature: ", T, " K")
                println(io, "# ", label, " P (bar)")
                for j in eachindex(pp)
                    println(io, fractions[j], " ", pp[j])
                end
            end
        end
    end
    (x_N2=xx, y_N2=yy, P_bar=pp, T=T,
     failed_index=failed, converged=failed == 0,
     status=failed == 0 ? "completed" : "stopped at unresolved bubble point")
end

function pcsaft_demo(q::NamedTuple)
    outputs = NamedTuple[]
    for phase in ("vapor", "liquid")
        qi = merge(q, (species=["N2", "CH4"], x=[0.2, 0.8],
                        T_K=90.0, P_Pa=1.5e5, phase=phase))
        push!(outputs, native_PT_base(qi))
    end
    db = query_database(q)
    hasethane = any(row -> row.name == "C2H6", db.compdatabase)
    if hasethane
        qi = merge(q, (species=["N2", "CH4", "C2H6"], x=[0.2, 0.2, 0.6],
                        T_K=90.0, P_Pa=1.5e5, phase="liquid"))
        r = native_PT_base(qi)
        inverse = pcsaft_Prho(merge(qi, (rho_kg_m3=r.rho,)))
        push!(outputs, merge(r, (T_Prho=inverse.T,)))
    end
    (examples=outputs, converged=true, ternary_available=hasethane,
     notes=hasethane ? "all source examples evaluated" :
        "ternary example requires an explicitly supplied ethane database")
end