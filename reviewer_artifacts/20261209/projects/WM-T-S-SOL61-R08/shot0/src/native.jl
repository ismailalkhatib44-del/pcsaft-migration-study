const DEFAULT_COMPOUNDS = joinpath(@__DIR__, "..", "DATABASE_PCSAFT",
                                  "COMPOUNDS_DATA_PC-SAFT_withASSO.data")
const DEFAULT_INTERACTIONS = joinpath(@__DIR__, "..", "DATABASE_PCSAFT",
                                     "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data")

function read_database_pcsaft(q::NamedTuple)
    compounds = NamedTuple[]
    interactions = NamedTuple[]
    seen = Set{String}()
    for line in eachline(get(q, :database_path, DEFAULT_COMPOUNDS))
        text = strip(line)
        (isempty(text) || startswith(text, "#")) && continue
        t = split(text)
        length(t) >= 5 || throw(ArgumentError("malformed compound database row"))
        name = String(t[1])
        name in seen && throw(ArgumentError("duplicate compound $name"))
        push!(seen, name)
        numeric(v) = parse(Float64, replace(v, 'D' => 'E', 'd' => 'e'))
        # Five-column nonassociation rows and supplied eight-column metadata
        # are both supported. References are retained.
        withasso = length(t) >= 8 &&
                   tryparse(Int, t[6]) !== nothing &&
                   tryparse(Float64, t[7]) !== nothing &&
                   tryparse(Float64, t[8]) !== nothing
        flag = withasso ? parse(Int, t[6]) : 0
        ae = withasso ? numeric(t[7]) : 0.0
        av = withasso ? numeric(t[8]) : 0.0
        refstart = withasso ? 9 : 6
        ref = length(t) >= refstart ? join(t[refstart:end], " ") : ""
        item = (name=name, molmass=numeric(t[2]), numseg=numeric(t[3]),
                segdiam=numeric(t[4]), segenerg=numeric(t[5]), assoflag=flag,
                assenerg=ae, assvol=av, ref=ref)
        all(v -> isfinite(v) && v > 0,
            (item.molmass, item.numseg, item.segdiam, item.segenerg)) ||
            throw(ArgumentError("invalid compound database parameters for $name"))
        push!(compounds, item)
    end
    pairs = Set{Tuple{String,String}}()
    for line in eachline(get(q, :interaction_path, DEFAULT_INTERACTIONS))
        text = strip(line)
        (isempty(text) || startswith(text, "#")) && continue
        t = split(text)
        length(t) >= 4 || throw(ArgumentError("malformed interaction database row"))
        n1, n2 = String(t[1]), String(t[2])
        pair = n1 <= n2 ? (n1, n2) : (n2, n1)
        pair in pairs && throw(ArgumentError("duplicate unordered interaction pair $pair"))
        push!(pairs, pair)
        a = parse(Float64, t[3])
        b = parse(Float64, t[4])
        isfinite(a) && isfinite(b) || throw(ArgumentError("nonfinite interaction coefficients"))
        push!(interactions, (name1=n1, name2=n2, a=a, b=b,
                             ref=length(t) > 4 ? join(t[5:end], " ") : ""))
    end
    isempty(compounds) && throw(ArgumentError("compound database is empty"))
    (compdatabase=compounds, compdatabase_interac=interactions, converged=true)
end

function speciesdata(q)
    db = read_database_pcsaft(q)
    names = strip.(String.(collect(q.species)))
    isempty(names) && throw(ArgumentError("species cannot be empty"))
    length(unique(names)) == length(names) ||
        throw(ArgumentError("species names must be distinct"))
    data = NamedTuple[]
    for name in names
        i = findfirst(r -> r.name == name, db.compdatabase)
        i === nothing && throw(ArgumentError("species $name is absent from supplied database"))
        push!(data, db.compdatabase[i])
    end
    (names=names, data=data, interactions=db.compdatabase_interac)
end

function interactionmatrix(data, T)
    n = length(data.names)
    k = zeros(n, n)
    for i in 1:n, j in (i + 1):n
        a, b = data.names[i], data.names[j]
        index = findfirst(r -> (r.name1 == a && r.name2 == b) ||
                               (r.name1 == b && r.name2 == a), data.interactions)
        index === nothing &&
            throw(ArgumentError("interaction parameters for $a and $b are absent"))
        r = data.interactions[index]
        k[i, j] = r.a + r.b * 1.0e-4 * T
        k[j, i] = k[i, j]
    end
    k
end

function namedparameters(q, T; data=speciesdata(q))
    any(r -> r.assoflag != 0, data.data) &&
        throw(ArgumentError("association EOS terms are unfinished and unsupported"))
    p = parameters(q.x, [r.numseg for r in data.data],
                   [r.segdiam for r in data.data], [r.segenerg for r in data.data],
                   interactionmatrix(data, T);
                   mass=[1000 * r.molmass for r in data.data])
    p, data
end

function extract_species_prop(q::NamedTuple)
    d = speciesdata(q)
    props = [(name=r.name, x=-99.0, molmass=r.molmass, numseg=r.numseg,
              segdiam=r.segdiam, segenerg=r.segenerg, assoflag=-99,
              assenerg=-99.0, assvol=-99.0) for r in d.data]
    (species_prop=props, converged=true)
end

function nativefields(s, p)
    rho = s.rho_mol_m3 * weighted(p.x, p.mass) / 1000
    merge(s, (rho=rho, rho_MKSA=rho, P=s.P_Pa, Psaft=s.P_Pa,
              T=s.T_K, ln_phi_k=s.lnphi, ln_phi=s.lnphi,
              ares=s.Ares_J_mol, a_res=s.Ares_J_mol,
              hressRT=s.Hres_J_mol / (SOURCE_R * s.T_K)))
end

function pcsaft_PT(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    P = positive(q.P_Pa, "P_Pa")
    phase = phasecheck(q.phase; stable=false)
    p, _ = namedparameters(q, T)
    s = homogeneous(T, P, p, phase; Rp=SOURCE_RP, Re=SOURCE_R)
    result = nativefields(s, p)
    s.converged || return result
    # Preserve the source optional hressRT algorithm: dimensional Helmholtz
    # finite differences at fixed P, with kij frozen at central T.
    pd = 1.0e-4
    s1 = homogeneous(T * (1 - pd), P, p, phase; Rp=SOURCE_RP, Re=SOURCE_R)
    s2 = homogeneous(T * (1 + pd), P, p, phase; Rp=SOURCE_RP, Re=SOURCE_R)
    if !s1.converged || !s2.converged
        return merge(result, (converged=false, reason="source enthalpy stencil failed", hressRT=NaN))
    end
    hlegacy = -(s2.Ares_J_mol - s1.Ares_J_mol) / (2 * pd * T * SOURCE_R) + s.Z - 1
    merge(result, (hressRT=hlegacy,))
end

function pcsaft_rhoT(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    rho = positive(q.rho_kg_m3, "rho_kg_m3")
    phasecheck(q.phase; stable=false)
    p, _ = namedparameters(q, T)
    M = weighted(p.x, p.mass) / 1000
    s = rawstate(T, rho / M, p; Rp=SOURCE_RP, Re=SOURCE_R)
    ok = s.Z > 0 && all(isfinite, s.lnphi)
    nativefields(merge(s, (converged=ok,
                          reason=ok ? "" : "nonpositive Z prevents fugacity evaluation")), p)
end

function P_pcsaft_rho(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    rho = positive(q.rho_kg_m3, "rho_kg_m3")
    p, _ = namedparameters(q, T)
    M = weighted(p.x, p.mass) / 1000
    s = rawstate(T, rho / M, p; Rp=SOURCE_RP, Re=SOURCE_R)
    ok = isfinite(s.P_Pa) && all(isfinite, s.muskT_k)
    nativefields(merge(s, (converged=ok, reason=ok ? "" : "nonfinite EOS evaluation")), p)
end

function P_pcsaft_eta(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    eta = positive(q.eta, "eta")
    eta < ETA_MAX || throw(DomainError(eta, "packing fraction exceeds closest packing"))
    p, _ = namedparameters(q, T)
    density = eta_pressure(T, eta, p; Rp=SOURCE_RP).rho
    s = rawstate(T, density, p; Rp=SOURCE_RP, Re=SOURCE_R)
    nativefields(merge(s, (converged=isfinite(s.P_Pa), reason="")), p)
end

Zandmu_pcsaft_PT(q::NamedTuple) = pcsaft_PT(q)

function pcsaft_Prho(q::NamedTuple)
    P = positive(q.P_Pa, "P_Pa")
    rho = positive(q.rho_kg_m3, "rho_kg_m3")
    phasecheck(q.phase; stable=false)
    data = speciesdata(q)
    p0, _ = namedparameters(q, 273.0; data=data)
    M = weighted(p0.x, p0.mass) / 1000
    rmol = rho / M
    function residual(T)
        p, _ = namedparameters(q, T; data=data)
        _, mm = moments(T, p.x, p.m, p.sigma, p.epsilon)
        eta = (pi / 6) * rmol * NUMBER_PER_MOLAR * mm[4]
        0 < eta < ETA_MAX || return nothing
        z = pz(T, rmol, p; Rp=SOURCE_RP)
        isfinite(z.P) ? z.P - P : nothing
    end
    brackets = Tuple{Float64,Float64}[]
    previous = nothing
    for T in exp.(range(log(1.0), log(1.0e5), length=241))
        f = residual(T)
        f === nothing && continue
        if f == 0
            push!(brackets, (T, T))
        elseif previous !== nothing && signbit(previous[2]) != signbit(f)
            push!(brackets, (previous[1], T))
        end
        previous = (T, f)
    end
    if isempty(brackets)
        return nativefields(statefailure(length(p0.x), "no P-rho temperature bracket in 1--100000 K"), p0)
    end
    scores = [abs(log(sqrt(a * b) / 273.0)) for (a, b) in brackets]
    a, b = brackets[argmin(scores)]
    fa = residual(a)
    T = a
    good = a == b
    for iteration in 1:120
        good && break
        T = (a + b) / 2
        fm = residual(T)
        fm === nothing && break
        if abs(fm) <= P * 1.0e-9
            good = true
            break
        end
        if signbit(fm) == signbit(fa)
            a, fa = T, fm
        else
            b = T
        end
    end
    p, _ = namedparameters(q, T; data=data)
    s = rawstate(T, rmol, p; Rp=SOURCE_RP, Re=SOURCE_R)
    ok = good && s.Z > 0 && all(isfinite, s.lnphi)
    nativefields(merge(s, (converged=ok,
                          reason=ok ? "" : "P-rho temperature solve failed")), p)
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    P = positive(q.P_Pa, "P_Pa")
    phase = phasecheck(q.phase; stable=false)
    data = speciesdata(q)
    function density(t)
        p, _ = namedparameters(q, t; data=data)
        s = homogeneous(t, P, p, phase; Rp=SOURCE_RP, Re=SOURCE_R)
        (s=s, rho=s.rho_mol_m3 * weighted(p.x, p.mass) / 1000)
    end
    d = density(T)
    d1 = density(T * (1 - 1.0e-4))
    d2 = density(T * (1 + 1.0e-4))
    ok = d.s.converged && d1.s.converged && d2.s.converged
    (alpha_V=ok ? -(d2.rho - d1.rho) / (2.0e-4 * T * d.rho) : NaN,
     converged=ok, reason=ok ? "" : "thermal expansion density stencil failed")
end

function heatandsound(q; corrected=false)
    T = positive(q.T_K, "T_K")
    P = positive(q.P_Pa, "P_Pa")
    phase = phasecheck(q.phase; stable=false)
    p, data = namedparameters(q, T)
    Cp0 = weighted(p.x, [cpideal(name, T) for name in data.names])
    s = homogeneous(T, P, p, phase; Rp=SOURCE_RP, Re=SOURCE_R)
    if !s.converged
        return (rho=NaN, Cp=NaN, Cv=NaN, ssound=NaN,
                converged=false, reason=s.reason)
    end
    M = weighted(p.x, p.mass) / 1000
    rho = s.rho_mol_m3 * M
    pd = 1.0e-3
    function z(t, r)
        pp, _ = namedparameters(q, t; data=data)
        pz(t, r / M, pp; Rp=SOURCE_RP)
    end
    c = z(T, rho)
    t1, t2 = z(T * (1 - pd), rho), z(T * (1 + pd), rho)
    r1, r2 = z(T, rho * (1 - pd)), z(T, rho * (1 + pd))
    aTT = SOURCE_R * (T * (1 + pd) * t2.a - 2 * T * c.a +
                     T * (1 - pd) * t1.a) / (T * pd)^2
    dPdrho = (r2.P - r1.P) / (2 * rho * pd)
    dPdT = (t2.P - t1.P) / (2 * T * pd)
    kT = 1 / (rho * dPdrho)
    alpha = kT * dPdT
    # Preserve source arithmetic-average molar mass by default.
    Mused = corrected ? M : sum(p.mass) / (1000 * length(p.mass))
    Cv = Cp0 - SOURCE_R - T * aTT
    Cp = Cv + T * alpha^2 / (kT * rho) * Mused
    sound2 = Cp / Cv / (kT * rho)
    ok = isfinite(Cp) && isfinite(Cv) && isfinite(sound2) && sound2 > 0 && kT > 0
    (rho=rho, Cp=Cp, Cv=Cv, ssound=ok ? sqrt(sound2) : NaN,
     k_T=kT, alpha=alpha, Cp0_idealgas=Cp0, molmass_average=Mused,
     converged=ok, reason=ok ? "" : "heat/sound result is nonfinite or mechanically invalid")
end

cpcv_ssound(q::NamedTuple) = heatandsound(q; corrected=false)
cpcv_ssound_corrected(q::NamedTuple) = heatandsound(q; corrected=true)

function binary_N2CH4_demo(q::NamedTuple)
    T = positive(get(q, :T_K, 110.0), "T_K")
    species = get(q, :species, ["N2", "CH4"])
    names = strip.(String.(collect(species)))
    names == ["N2", "CH4"] ||
        throw(ArgumentError("the source diagram is ordered N2, CH4"))
    count = Int(get(q, :N_N2, 3000))
    count >= 2 || throw(ArgumentError("N_N2 must be at least two"))
    start = Float64(get(q, :x_N2_1, 0.0001))
    finish = Float64(get(q, :x_N2_2, 0.999))
    0 < start < finish < 1 || throw(ArgumentError("diagram bounds must satisfy 0 < start < finish < 1"))
    base = merge(q, (species=names, x=[start, 1 - start]))
    p, _ = namedparameters(base, T)
    xx = Float64[]
    yy = Float64[]
    pressures = Float64[]
    rows = NamedTuple[]
    Pguess = get(q, :P_Pa, 100.0)
    yguess = [0.99999, 0.00001]
    step = (finish - start) / (count - 1)
    reason = ""
    for i in 1:(count - 1)
        x1 = start + (i - 1) * step
        pp = withx(p, [x1, 1 - x1])
        row = bubbleinternal(T, pp; Rp=SOURCE_RP, Re=SOURCE_R,
                             P0=Pguess, y0=yguess)
        if !row.converged
            reason = "diagram stopped at point $i: " * row.reason
            break
        end
        push!(xx, x1)
        push!(yy, row.y_vapor[1])
        push!(pressures, row.P_Pa / 1.0e5)
        push!(rows, row)
        Pguess, yguess = row.P_Pa, row.y_vapor
    end
    (xN2=xx, yN2=yy, P_bar=pressures, rows=rows,
     converged=length(xx) == count - 1, reason=reason, T_K=T)
end

function write_binary_diagram(q::NamedTuple)
    d = binary_N2CH4_demo(q)
    liquid_path = get(q, :file_out_L, "binary_diag_N2CH4_L.dat")
    vapor_path = get(q, :file_out_V, "binary_diag_N2CH4_V.dat")
    for (path, xx, label) in ((liquid_path, d.xN2, "xN2 (liq)"),
                              (vapor_path, d.yN2, "yN2 (vap)"))
        open(path, "w") do io
            println(io, "# PC-SAFT-Titan -- Daniel Cordier; Julia migration")
            println(io, "# Temperature: ", d.T_K, " K")
            println(io, "# Species 1: N2; Species 2: CH4")
            println(io, "# ", label, "   P (bar)")
            for i in eachindex(xx)
                @printf(io, "%15.7E%15.7E\n", xx[i], d.P_bar[i])
            end
            if !d.converged
                println(io, "# INCOMPLETE: ", d.reason)
            end
        end
    end
    merge(d, (file_out_L=String(liquid_path), file_out_V=String(vapor_path)))
end

function pcsaft_demo(q::NamedTuple)
    base = merge(q, (species=["N2", "CH4"], x=[0.20, 0.80],
                     P_Pa=1.5e5, T_K=90.0))
    vapor = pcsaft_PT(merge(base, (phase="vapor",)))
    liquid = pcsaft_PT(merge(base, (phase="liquid",)))
    inverse = liquid.converged ?
        pcsaft_Prho(merge(base, (phase="liquid", rho_kg_m3=liquid.rho))) :
        nothing
    (vapor=vapor, liquid=liquid, inverse=inverse,
     ternary_supported=false,
     converged=vapor.converged && liquid.converged &&
               inverse !== nothing && inverse.converged,
     notes="The third source example requires unavailable C2H6 database rows and interactions.")
end