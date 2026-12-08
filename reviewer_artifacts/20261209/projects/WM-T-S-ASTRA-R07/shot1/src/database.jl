const DEFAULT_DATA_DIRECTORY = normpath(joinpath(@__DIR__, "..", "data", "DATABASE_PCSAFT"))

function component_record(name, M, m, sig, e, flag, ea, ka, ref)
    return (name=String(name), molmass=Float64(M), numseg=Float64(m),
            segdiam=Float64(sig), segenerg=Float64(e), assoflag=Int(flag),
            assenerg=Float64(ea), assvol=Float64(ka), ref=String(ref))
end

pair_record(a, b, c, d, ref) =
    (name1=String(a), name2=String(b), a=Float64(c), b=Float64(d), ref=String(ref))

pairkey(a, b) = a <= b ? (String(a), String(b)) : (String(b), String(a))

function read_database_pcsaft(q::NamedTuple)
    dir = get(q, :database_directory, DEFAULT_DATA_DIRECTORY)
    cf = joinpath(dir, "COMPOUNDS_DATA_PC-SAFT_withASSO.data")
    kf = joinpath(dir, "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data")
    comps = NamedTuple[]
    pairs = NamedTuple[]
    for line in eachline(cf)
        s = strip(line)
        (isempty(s) || startswith(s, "#")) && continue
        v = split(s)
        length(v) >= 5 || throw(ArgumentError("short component database row"))
        nums = parse.(Float64, v[2:5])
        with_association = length(v) >= 8 && !isnothing(tryparse(Int, v[6])) &&
            !isnothing(tryparse(Float64, v[7])) && !isnothing(tryparse(Float64, v[8]))
        flag = with_association ? parse(Int, v[6]) : 0
        ea = with_association ? parse(Float64, v[7]) : 0.0
        ka = with_association ? parse(Float64, v[8]) : 0.0
        start = with_association ? 9 : 6
        ref = length(v) >= start ? join(v[start:end], " ") : ""
        push!(comps, component_record(v[1], nums..., flag, ea, ka, ref))
    end
    for line in eachline(kf)
        s = strip(line)
        (isempty(s) || startswith(s, "#")) && continue
        v = split(s)
        length(v) >= 4 || throw(ArgumentError("short interaction database row"))
        push!(pairs, pair_record(v[1], v[2], parse(Float64, v[3]), parse(Float64, v[4]),
                                length(v) >= 5 ? join(v[5:end], " ") : ""))
    end
    dataset = get(q, :dataset, "source")
    if dataset == "titan2021"
        push!(comps, component_record("C2H6", 30.0690e-3, 1.6114, 3.5245, 190.9926,
                                     0, 0, 0, "Cordier et al. 2021, Table 1 and page 4"))
        push!(pairs, pair_record("C2H6", "N2", 0.07, 0, "Cordier et al. 2021, page 4"))
        push!(pairs, pair_record("C2H6", "CH4", 0.0, 0, "Cordier et al. 2021, page 4"))
    elseif dataset == "public_fixture"
        push!(comps, component_record("propane", 44.0956e-3, 2.0020, 3.6184, 208.110,
                                     0, 0, 0, "supplied protocol/component_parameters.csv"))
        push!(comps, component_record("n-hexane", 86.1754e-3, 3.0576, 3.7983, 236.770,
                                     0, 0, 0, "supplied protocol/component_parameters.csv"))
        push!(pairs, pair_record("CH4", "propane", 0, 0, "public predictive test convention"))
        push!(pairs, pair_record("propane", "n-hexane", 0, 0, "public predictive test convention"))
    elseif dataset != "source"
        throw(ArgumentError("dataset must be source, titan2021, or public_fixture"))
    end
    length(unique(c.name for c in comps)) == length(comps) ||
        throw(ArgumentError("duplicate component database entry"))
    length(unique(pairkey(c.name1, c.name2) for c in pairs)) == length(pairs) ||
        throw(ArgumentError("duplicate or reversed duplicate interaction"))
    for c in comps
        all(t -> isfinite(t) && t > 0, (c.molmass, c.numseg, c.segdiam, c.segenerg)) ||
            throw(ArgumentError("invalid positive component parameters for $(c.name)"))
    end
    for k in pairs
        isfinite(k.a) && isfinite(k.b) || throw(ArgumentError("nonfinite interaction coefficient"))
        k.name1 != k.name2 || throw(ArgumentError("self interaction database row is not allowed"))
    end
    return (converged=true, compdatabase=comps, compdatabase_interac=pairs, dataset=dataset)
end

function find_components(names, db)
    out = NamedTuple[]
    for s in names
        name = strip(String(s))
        i = findfirst(c -> c.name == name, db.compdatabase)
        isnothing(i) && throw(ArgumentError("species '$name' absent from selected database"))
        push!(out, db.compdatabase[i])
    end
    return out
end

function extract_species_prop(q::NamedTuple)
    db = read_database_pcsaft(q)
    cc = find_components(q.species, db)
    return (converged=true, species_prop=[merge(c, (x=-99.0,)) for c in cc])
end

function interactions(T, names, db)
    n = length(names)
    k = zeros(typeof(T + 0.0), n, n)
    for i in 1:n, j in i+1:n
        key = pairkey(names[i], names[j])
        at = findfirst(c -> pairkey(c.name1, c.name2) == key, db.compdatabase_interac)
        isnothing(at) && throw(ArgumentError("missing interaction for $(names[i]), $(names[j]); no zero default"))
        row = db.compdatabase_interac[at]
        k[i, j] = row.a + row.b * 1e-4 * T
        k[j, i] = k[i, j]
    end
    return k
end

function native_context(q::NamedTuple, T)
    names = strip.(String.(collect(q.species)))
    !isempty(names) && length(unique(names)) == length(names) ||
        throw(ArgumentError("species must be nonempty and unique"))
    db = read_database_pcsaft(q)
    cc = find_components(names, db)
    all(c -> c.assoflag == 0 && c.assenerg == 0 && c.assvol == 0, cc) ||
        throw(ArgumentError("association terms are unfinished in the source and unsupported"))
    p = model(q.x, [c.numseg for c in cc], [c.segdiam for c in cc],
              [c.segenerg for c in cc], interactions(T, names, db))
    return (p=p, M=[1000c.molmass for c in cc], names=names, db=db,
            kij_at=t -> interactions(t, names, db))
end