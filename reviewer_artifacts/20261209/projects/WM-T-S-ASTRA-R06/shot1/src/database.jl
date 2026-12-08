function data_paths(q)
    dataset = String(get(q, :dataset, "source"))
    files = if dataset == "source"
        ("COMPOUNDS_DATA_PC-SAFT_withASSO.data",
         "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data")
    elseif dataset == "cordier2021"
        ("cordier2021_compounds.data", "cordier2021_interactions.data")
    elseif dataset == "protocol"
        ("protocol_compounds.data", "protocol_interactions.data")
    else
        throw(ArgumentError("unknown dataset: $dataset"))
    end
    (String(get(q, :compound_file, joinpath(DATA_DIR, files[1]))),
     String(get(q, :interaction_file, joinpath(DATA_DIR, files[2]))))
end

function read_database_pcsaft(q::NamedTuple)
    cf, kf = data_paths(q)
    compounds = NamedTuple[]
    pairs = NamedTuple[]
    seen = Set{String}()
    pairseen = Set{Tuple{String,String}}()
    for line in eachline(cf)
        line = strip(line)
        (isempty(line) || startswith(line, "#")) && continue
        a = split(line)
        length(a) >= 8 || throw(ArgumentError("invalid compound row: $line"))
        name = String(a[1])
        name in seen && throw(ArgumentError("duplicate compound: $name"))
        push!(seen, name)
        vals = parse.(Float64, a[2:5])
        all(t -> isfinite(t) && t > 0, vals) ||
            throw(ArgumentError("invalid pure-component parameters: $name"))
        flag = parse(Int, a[6])
        en, vol = parse(Float64,a[7]), parse(Float64,a[8])
        push!(compounds, (name=name, molmass=vals[1], numseg=vals[2],
              segdiam=vals[3], segenerg=vals[4], assoflag=flag,
              assenerg=en, assvol=vol, ref=join(a[9:end], " ")))
    end
    for line in eachline(kf)
        line = strip(line)
        (isempty(line) || startswith(line, "#")) && continue
        v = split(line)
        length(v) >= 4 || throw(ArgumentError("invalid interaction row: $line"))
        n1, n2 = String(v[1]), String(v[2])
        key = n1 <= n2 ? (n1,n2) : (n2,n1)
        key in pairseen && throw(ArgumentError("duplicate unordered pair: $key"))
        push!(pairseen, key)
        a, b = parse(Float64,v[3]), parse(Float64,v[4])
        isfinite(a) && isfinite(b) || throw(ArgumentError("nonfinite interaction"))
        push!(pairs, (name1=n1, name2=n2, a=a, b=b, ref=join(v[5:end]," ")))
    end
    isempty(compounds) && throw(ArgumentError("empty compound database"))
    (converged=true, compdatabase=compounds, compdatabase_interac=pairs)
end

function requested_species(q)
    haskey(q, :species) || throw(ArgumentError("species is required"))
    q.species isa AbstractVector || throw(ArgumentError("species must be a vector"))
    names = strip.(String.(q.species))
    isempty(names) && throw(ArgumentError("species cannot be empty"))
    length(unique(names)) == length(names) ||
        throw(ArgumentError("duplicate species names"))
    names
end

function extract_species_prop(q::NamedTuple)
    names = requested_species(q)
    db = read_database_pcsaft(q)
    props = NamedTuple[]
    for name in names
        j = findfirst(c -> c.name == name, db.compdatabase)
        j === nothing && throw(ArgumentError("species $name is absent from selected database"))
        c = db.compdatabase[j]
        push!(props, merge(c, (x=-99.0,)))
    end
    (converged=true, species_prop=props)
end

function named_model(q, T)
    names = requested_species(q)
    db = read_database_pcsaft(q)
    cs = NamedTuple[]
    for name in names
        j = findfirst(c -> c.name == name, db.compdatabase)
        j === nothing && throw(ArgumentError("species $name is absent from selected database"))
        c = db.compdatabase[j]
        c.assoflag == 0 ||
            throw(ArgumentError("association terms are unfinished and unsupported"))
        push!(cs,c)
    end
    n = length(names)
    kij, dk = zeros(n,n), zeros(n,n)
    for i in 1:n, j in i+1:n
        found = findfirst(c -> (c.name1 == names[i] && c.name2 == names[j]) ||
                              (c.name2 == names[i] && c.name1 == names[j]),
                          db.compdatabase_interac)
        found === nothing &&
            throw(ArgumentError("missing interaction parameters for $(names[i]), $(names[j])"))
        pair = db.compdatabase_interac[found]
        kij[i,j] = kij[j,i] = pair.a + pair.b*1e-4*T
        dk[i,j] = dk[j,i] = pair.b*1e-4
    end
    haskey(q,:x) || throw(ArgumentError("x is required"))
    p = parameters(q.x, [c.numseg for c in cs], [c.segdiam for c in cs],
                   [c.segenerg for c in cs], [1000c.molmass for c in cs], kij)
    (p=p, dk=dk, species=names)
end

function univ_cst(q::NamedTuple)
    # Match source orientation a(0:2,0:6), b(0:2,0:6).
    (converged=true, a=permutedims(A), b=permutedims(B))
end