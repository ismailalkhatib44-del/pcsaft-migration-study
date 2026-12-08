const DATABASE_DIR = normpath(joinpath(@__DIR__, "..", "DATABASE_PCSAFT"))

function read_source_database(directory=DATABASE_DIR)
    compounds = NamedTuple[]
    interactions = NamedTuple[]
    names = Set{String}()
    pairs = Set{Tuple{String, String}}()
    cf = joinpath(directory, "COMPOUNDS_DATA_PC-SAFT_withASSO.data")
    kf = joinpath(directory, "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data")
    for line in eachline(cf)
        (isempty(strip(line)) || startswith(strip(line), "#")) && continue
        length(line) >= 15 || throw(ArgumentError("short compound database row"))
        name = strip(line[1:15])
        words = split(line[16:end])
        length(words) >= 7 || throw(ArgumentError("incomplete compound row"))
        name in names && throw(ArgumentError("duplicate compound $name"))
        push!(names, name)
        v = parse.(Float64, words[1:7])
        push!(compounds, (name=name, molmass=v[1], numseg=v[2],
                         segdiam=v[3], segenerg=v[4], assoflag=Int(v[5]),
                         assenerg=v[6], assvol=v[7],
                         ref=join(words[8:end], " ")))
    end
    for line in eachline(kf)
        (isempty(strip(line)) || startswith(strip(line), "#")) && continue
        length(line) >= 30 || throw(ArgumentError("short interaction database row"))
        name1, name2 = strip(line[1:15]), strip(line[16:30])
        words = split(line[31:end])
        length(words) >= 2 || throw(ArgumentError("incomplete interaction row"))
        key = name1 < name2 ? (name1, name2) : (name2, name1)
        key in pairs && throw(ArgumentError("duplicate unordered interaction pair $key"))
        push!(pairs, key)
        push!(interactions, (name1=name1, name2=name2,
                            a=parse(Float64, words[1]), b=parse(Float64, words[2]),
                            ref=join(words[3:end], " ")))
    end
    isempty(compounds) && throw(ArgumentError("empty compound database"))
    (compdatabase=compounds, compdatabase_interac=interactions)
end

function read_database_pcsaft(q::NamedTuple)
    directory = hasproperty(q, :database_directory) ? String(q.database_directory) : DATABASE_DIR
    merge(read_source_database(directory), (converged=true,))
end

function source_properties(species; directory=DATABASE_DIR)
    db = read_source_database(directory)
    names = strip.(String.(collect(species)))
    isempty(names) && throw(ArgumentError("no source species"))
    length(unique(names)) == length(names) ||
        throw(ArgumentError("duplicate species entries"))
    props = NamedTuple[]
    for name in names
        i = findfirst(r -> r.name == name, db.compdatabase)
        i === nothing && throw(ArgumentError("species $name absent from supplied database"))
        push!(props, db.compdatabase[i])
    end
    props, db.compdatabase_interac
end

function extract_species_prop(q::NamedTuple)
    props, _ = source_properties(q.species)
    out = [(name=p.name, x=-99.0, molmass=p.molmass, numseg=p.numseg,
            segdiam=p.segdiam, segenerg=p.segenerg, assoflag=-99,
            assenerg=-99.0, assvol=-99.0) for p in props]
    (species_prop=out, converged=true)
end

function source_interactions(props, rows, T)
    N = length(props)
    k = zeros(N, N)
    for i in 1:N, j in (i + 1):N
        a, b = props[i].name, props[j].name
        row = findfirst(r -> (r.name1 == a && r.name2 == b) ||
                            (r.name1 == b && r.name2 == a), rows)
        row === nothing && throw(ArgumentError("missing source interaction for $a and $b"))
        r = rows[row]
        k[i, j] = k[j, i] = r.a + 1e-4 * r.b * T
    end
    k
end

function native_parameters(q, T)
    props, rows = source_properties(q.species)
    p = parameters(q.x, [r.numseg for r in props], [r.segdiam for r in props],
                   [r.segenerg for r in props], [1000r.molmass for r in props],
                   source_interactions(props, rows, T))
    p
end

native_homogeneous(T, P, p, ph) =
    homogeneous(T, P, p, ph; nav=SOURCE_NA, kb=SOURCE_KB, gasR=SOURCE_R)

function native_result(s)
    (rho=s.rho_kg_m3, T=s.T_K, P=s.P_Pa, Psaft=s.P_Pa, Z=s.Z,
     eta=s.eta, muskT_k=s.muskT_k, ln_phi_k=s.lnphi,
     a_res=s.Ares_J_mol, ares=s.Ares_J_mol, converged=s.converged)
end

function pcsaft_rhoT(q::NamedTuple)
    phasecheck(q.phase; stable=false)
    T = positive(q.T_K, "T_K")
    rho = positive(q.rho_kg_m3, "rho_kg_m3")
    p = native_parameters(q, T)
    rr = rho / (sum(p.x .* p.mass) / 1000)
    s = properties_at_density(T, rr, p;
                             nav=SOURCE_NA, kb=SOURCE_KB, gasR=SOURCE_R)
    merge(native_result(s), (status=s.converged ? "evaluated" : "nonpositive Z or nonfinite state",))
end

function P_pcsaft_rho(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    rho = positive(q.rho_kg_m3, "rho_kg_m3")
    p = native_parameters(q, T)
    r = pressure_internal(T, rho / (sum(p.x .* p.mass) / 1000), p;
                          nav=SOURCE_NA, kb=SOURCE_KB, gasR=SOURCE_R)
    # The native pressure routine also provides chemical potentials. They
    # remain defined for negative Z, while fugacity coefficients do not.
    s = properties_at_density(T, rho / (sum(p.x .* p.mass) / 1000), p;
                              nav=SOURCE_NA, kb=SOURCE_KB, gasR=SOURCE_R)
    merge(native_result(s), (converged=r.converged,))
end

function P_pcsaft_eta(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    eta = Float64(q.eta)
    checkpacking(eta)
    p = native_parameters(q, T)
    n = 6eta / (pi * sum(p.x .* p.m .* diameters(T, p).^3))
    rr = n / (SOURCE_NA * 1e-30)
    s = properties_at_density(T, rr, p;
                              nav=SOURCE_NA, kb=SOURCE_KB, gasR=SOURCE_R)
    merge(native_result(s),
          (converged=all(isfinite, (s.P_Pa, s.Z, s.Ares_J_mol)) &&
                     all(isfinite, s.muskT_k),))
end

function Zandmu_pcsaft_PT(q::NamedTuple)
    T, P = positive(q.T_K, "T_K"), positive(q.P_Pa, "P_Pa")
    ph = phasecheck(q.phase; stable=false)
    s = native_homogeneous(T, P, native_parameters(q, T), ph)
    merge(native_result(s), (status=s.status,))
end

function pcsaft_PT(q::NamedTuple)
    T, P = positive(q.T_K, "T_K"), positive(q.P_Pa, "P_Pa")
    ph = phasecheck(q.phase; stable=false)
    p = native_parameters(q, T)
    s = native_homogeneous(T, P, p, ph)
    !s.converged && return merge(native_result(s), (hressRT=NaN, status=s.status))
    h = T * 1e-4
    # Preserve the source's optional hressRT calculation, including its
    # fixed-P derivative of DIMENSIONAL molar A and its frozen kij.
    minus = native_homogeneous(T - h, P, p, ph)
    plus = native_homogeneous(T + h, P, p, ph)
    ok = minus.converged && plus.converged
    hs = ok ? -(plus.Ares_J_mol - minus.Ares_J_mol) / (2h * SOURCE_R) + s.Z - 1 : NaN
    merge(native_result(s),
          (hressRT=hs, Hres_corrected_J_mol=s.Hres_J_mol,
           converged=ok, status=ok ? "converged" : "enthalpy derivative failed"))
end

function solve_native_Prho(q)
    P = positive(q.P_Pa, "P_Pa")
    rho = positive(q.rho_kg_m3, "rho_kg_m3")
    phasecheck(q.phase; stable=false)
    props, rows = source_properties(q.species)
    function at(T)
        p = parameters(q.x, [r.numseg for r in props], [r.segdiam for r in props],
                       [r.segenerg for r in props], [1000r.molmass for r in props],
                       source_interactions(props, rows, T))
        rr = rho / (sum(p.x .* p.mass) / 1000)
        n = rr * SOURCE_NA * 1e-30
        eta = packing(T, n, p)
        0 < eta < ETA_MAX || return nothing
        k = kernel(T, n, p)
        v = k.Z * SOURCE_KB * T * n * 1e30
        isfinite(v) ? (f=v - P, p=p, rr=rr) : nothing
    end
    brackets = Tuple{Float64, Float64}[]
    previous = nothing
    for T in exp.(range(log(0.01), log(1e5); length=400))
        r = at(T)
        if r === nothing
            previous = nothing
            continue
        end
        if abs(r.f) < 1e-9 * max(P, 1.0)
            push!(brackets, (T, T))
        elseif previous !== nothing && signbit(r.f) != signbit(previous.f)
            push!(brackets, (previous.T, T))
        end
        previous = (T=T, f=r.f)
    end
    isempty(brackets) &&
        return failed_state(NaN, P, length(q.x), "no positive temperature root in 0.01 to 100000 K")
    idx = argmin([abs(log(sqrt(a * b) / 273)) for (a, b) in brackets])
    a, b = brackets[idx]
    fa = at(a).f
    T = (a + b) / 2
    iters = 0
    for it in 1:100
        iters = it
        T = (a + b) / 2
        r = at(T)
        abs(r.f) < 1e-9 * max(P, 1.0) && break
        if signbit(r.f) == signbit(fa)
            a, fa = T, r.f
        else
            b = T
        end
    end
    r = at(T)
    s = properties_at_density(T, r.rr, r.p;
                              nav=SOURCE_NA, kb=SOURCE_KB, gasR=SOURCE_R)
    ok = s.converged && abs(r.f) < 1e-8 * max(P, 1.0)
    merge(s, (converged=ok, status=ok ? "converged" : "temperature residual too large",
              iterations=iters))
end

function pcsaft_Prho(q::NamedTuple)
    s = solve_native_Prho(q)
    merge(native_result(s), (status=s.status,))
end
Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    T, P = positive(q.T_K, "T_K"), positive(q.P_Pa, "P_Pa")
    ph = phasecheck(q.phase; stable=false)
    s = native_homogeneous(T, P, native_parameters(q, T), ph)
    h = T * 1e-4
    sm = native_homogeneous(T - h, P, native_parameters(q, T - h), ph)
    sp = native_homogeneous(T + h, P, native_parameters(q, T + h), ph)
    ok = s.converged && sm.converged && sp.converged
    alpha = ok ? -(sp.rho_kg_m3 - sm.rho_kg_m3) / (2h * s.rho_kg_m3) : NaN
    (alpha_V=alpha, converged=ok, status=ok ? "converged" : "density derivative failed")
end

function cpcv_ssound(q::NamedTuple)
    T, P = positive(q.T_K, "T_K"), positive(q.P_Pa, "P_Pa")
    ph = phasecheck(q.phase; stable=false)
    p = native_parameters(q, T)
    cp0 = sum(p.x[i] * source_cp0(strip(String(q.species[i])), T)
              for i in eachindex(p.x))
    s = native_homogeneous(T, P, p, ph)
    !s.converged && return (rho=NaN, Cp=NaN, Cv=NaN, ssound=NaN,
                             converged=false, status=s.status)
    rho = s.rho_kg_m3
    function rt(temp, dens)
        pp = native_parameters(q, temp)
        rr = dens / (sum(pp.x .* pp.mass) / 1000)
        pressure_internal(temp, rr, pp;
                          nav=SOURCE_NA, kb=SOURCE_KB, gasR=SOURCE_R)
    end
    h, dr = T * 1e-3, rho * 1e-3
    center = rt(T, rho)
    tm, tp = rt(T - h, rho), rt(T + h, rho)
    rm, rp = rt(T, rho - dr), rt(T, rho + dr)
    att = (tp.Ares_J_mol - 2center.Ares_J_mol + tm.Ares_J_mol) / h^2
    pr = (rp.P_Pa - rm.P_Pa) / (2dr)
    pt = (tp.P_Pa - tm.P_Pa) / (2h)
    kT = 1 / (rho * pr)
    alpha = kT * pt
    Cv = cp0 - SOURCE_R - T * att
    # Preserve the source's arithmetic mean, although it is not the correct
    # mixture molar mass. A separately named corrected Cp is also returned.
    source_mass = sum(p.mass) / length(p.mass) / 1000
    mixture_mass = sum(p.x .* p.mass) / 1000
    Cp = Cv + T * alpha^2 / (kT * rho) * source_mass
    correctedCp = Cv + T * alpha^2 / (kT * rho) * mixture_mass
    w2 = Cp / Cv / (kT * rho)
    ok = all(isfinite, (Cp, Cv, w2, kT)) && kT > 0 && w2 > 0
    (rho=rho, Cp=Cp, Cv=Cv, ssound=ok ? sqrt(w2) : NaN,
     Cp_corrected_mixture=correctedCp, k_T=kT, alpha=alpha,
     converged=ok, status=ok ? "evaluated" : "invalid acoustic or derivative result")
end

function binary_N2CH4_demo(q::NamedTuple)
    names = strip.(String.(q.species))
    length(names) == 2 || throw(ArgumentError("binary demo requires two species"))
    T = positive(q.T_K, "T_K")
    p = native_parameters(q, T)
    r = bubble_point(T, p.x, p.m, p.sigma, p.epsilon, p.mass, p.kij)
    (P=r.P_Pa, y=r.y_vapor, rho_L=r.rho_liquid_mol_m3 *
        sum(p.x .* p.mass) / 1000,
     rho_V=r.rho_vapor_mol_m3 * sum(r.y_vapor .* p.mass) / 1000,
     x=copy(p.x), converged=r.converged, status=r.status)
end

function pcsaft_demo(q::NamedTuple)
    pcsaft_PT(q)
end