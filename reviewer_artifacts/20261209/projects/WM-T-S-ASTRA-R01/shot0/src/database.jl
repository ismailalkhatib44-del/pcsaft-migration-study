const DATA_DIR = normpath(joinpath(@__DIR__,"..","DATABASE_PCSAFT"))

function read_compounds(path)
    rows = NamedTuple[]
    seen = Set{String}()
    for line in eachline(path)
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        t = split(s;limit=9)
        length(t) >= 8 || throw(ArgumentError("invalid compound row: $s"))
        name = String(t[1])
        name in seen && throw(ArgumentError("duplicate compound $name"))
        push!(seen,name)
        M, m, sig, e = parse.(Float64,t[2:5])
        all(z -> isfinite(z) && z > 0,(M,m,sig,e)) ||
            throw(ArgumentError("invalid compound parameters"))
        flag = parse(Int,t[6])
        ae, av = parse.(Float64,t[7:8])
        push!(rows,(name=name,molmass=M,numseg=m,segdiam=sig,segenerg=e,
                    assoflag=flag,assenerg=ae,assvol=av,
                    ref=length(t)==9 ? String(t[9]) : ""))
    end
    isempty(rows) && throw(ArgumentError("empty compound database"))
    rows
end

pairkey(a,b) = a <= b ? (String(a),String(b)) : (String(b),String(a))

function read_interactions(path)
    rows = NamedTuple[]
    seen = Set{Tuple{String,String}}()
    for line in eachline(path)
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        t = split(s;limit=5)
        length(t) >= 4 || throw(ArgumentError("invalid interaction row"))
        a, b = parse.(Float64,t[3:4])
        all(isfinite,(a,b)) || throw(ArgumentError("nonfinite interaction"))
        key = pairkey(t[1],t[2])
        key in seen && throw(ArgumentError("duplicate/reversed interaction $key"))
        push!(seen,key)
        push!(rows,(name1=String(t[1]),name2=String(t[2]),a=a,b=b,
                    ref=length(t)==5 ? String(t[5]) : ""))
    end
    rows
end

function database(q)
    set = String(get(q,:parameter_set,"source"))
    set in ("source","titan2021","protocol") ||
        throw(ArgumentError("parameter_set must be source, titan2021, or protocol"))
    suffix = set == "source" ? "" : "_"*set
    cpath = get(q,:compound_file,joinpath(DATA_DIR,"compounds"*suffix*".data"))
    ipath = get(q,:interaction_file,joinpath(DATA_DIR,"interactions"*suffix*".data"))
    read_compounds(cpath), read_interactions(ipath)
end

function read_database_pcsaft(q::NamedTuple)
    c, i = database(q)
    (converged=true,compdatabase=c,compdatabase_interac=i)
end

function extract_species_prop(q::NamedTuple)
    rows, _ = database(q)
    hasproperty(q,:species) || throw(ArgumentError("species is required"))
    names = strip.(String.(q.species))
    isempty(names) && throw(ArgumentError("empty species"))
    found = NamedTuple[]
    for name in names
        i = findfirst(r -> r.name == name,rows)
        i === nothing && throw(ArgumentError("species $name is absent from selected database"))
        # Real association metadata are returned instead of source -99 sentinels.
        push!(found,merge(rows[i],(x=-99.0,)))
    end
    (converged=true,species_prop=found)
end

function named_parameters(q)
    props = extract_species_prop(q).species_prop
    names = [p.name for p in props]
    length(unique(names)) == length(names) ||
        throw(ArgumentError("duplicate species names"))
    any(p -> p.assoflag != 0,props) &&
        throw(ArgumentError("association is unfinished in the supplied source and is unsupported"))
    x = composition(q.x,length(names))
    m = [p.numseg for p in props]
    sig = [p.segdiam for p in props]
    e = [p.segenerg for p in props]
    mw = [1000*p.molmass for p in props]
    _, interactions = database(q)
    ka = zeros(length(x),length(x))
    kb = zeros(length(x),length(x))
    for i in eachindex(x), j in i+1:length(x)
        key = pairkey(names[i],names[j])
        row = findfirst(r -> pairkey(r.name1,r.name2)==key,interactions)
        row === nothing && throw(ArgumentError("missing interaction parameters for $key"))
        ka[i,j] = ka[j,i] = interactions[row].a
        kb[i,j] = kb[j,i] = interactions[row].b*1e-4
    end
    (; names,x,m,sig,e,mw,ka,kb)
end

function interaction_parameters(q::NamedTuple)
    v = named_parameters(q)
    T = positive(q.T_K,"T_K")
    (converged=true,k_ij=v.ka+T*v.kb,dk_ij_dT=v.kb)
end