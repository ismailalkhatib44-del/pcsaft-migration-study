const DEFAULT_DB = normpath(joinpath(@__DIR__,"..","DATABASE_PCSAFT"))
const SUPPLEMENT = normpath(joinpath(@__DIR__,"..","data"))
const COMPOUND_FILE = "COMPOUNDS_DATA_PC-SAFT_withASSO.data"
const PAIR_FILE = "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"

function _names(v)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("species must be a vector of compound names"))
    all(s -> s isa AbstractString,v) ||
        throw(ArgumentError("compound names must be strings"))
    names = String[String(strip(s)) for s in v]
    !isempty(names) && all(s -> !isempty(s),names) ||
        throw(ArgumentError("empty species name or list"))
    return names
end

function _number(s)
    v = tryparse(Float64,replace(replace(s,'D'=>'E'),'d'=>'e'))
    v !== nothing && isfinite(v) || throw(ArgumentError("invalid database number $s"))
    return v
end

function _read_species!(db,file)
    isfile(file) || throw(ArgumentError("missing compound database $file"))
    for (line_number,line) in enumerate(eachline(file))
        row = strip(line)
        (isempty(row) || startswith(row,"#")) && continue
        f = split(row)
        length(f) >= 5 || throw(ArgumentError("invalid compound row $line_number"))
        name = String(f[1])
        any(r -> r.name == name,db) &&
            throw(ArgumentError("duplicate compound $name"))
        values = [_positive(_number(f[i]),"compound parameter") for i in 2:5]
        flag = 0
        energy = 0.0
        volume = 0.0
        refindex = 6
        if length(f) >= 8 && f[6] in ("0","1")
            flag = parse(Int,f[6])
            energy = _number(f[7])
            volume = _number(f[8])
            refindex = 9
        end
        ref = length(f) >= refindex ? join(f[refindex:end]," ") : ""
        push!(db,(name=name,molmass=values[1],numseg=values[2],
                  segdiam=values[3],segenerg=values[4],assoflag=flag,
                  assenerg=energy,assvol=volume,ref=ref))
    end
    return db
end

_pairkey(a,b) = a <= b ? (a,b) : (b,a)

function _read_pairs!(pairs,file)
    isfile(file) || throw(ArgumentError("missing interaction database $file"))
    seen = Set{Tuple{String,String}}()
    for r in pairs
        push!(seen,_pairkey(r.name1,r.name2))
    end
    for (line_number,line) in enumerate(eachline(file))
        row = strip(line)
        (isempty(row) || startswith(row,"#")) && continue
        f = split(row)
        length(f) >= 4 || throw(ArgumentError("invalid interaction row $line_number"))
        s1,s2 = String(f[1]),String(f[2])
        s1 != s2 || throw(ArgumentError("self interaction in database"))
        key = _pairkey(s1,s2)
        key in seen && throw(ArgumentError("duplicate pair $s1 and $s2"))
        push!(seen,key)
        ref = length(f) > 4 ? join(f[5:end]," ") : ""
        push!(pairs,(name1=s1,name2=s2,a=_number(f[3]),b=_number(f[4]),ref=ref))
    end
    return pairs
end

"""
Read the two supplied parameter files, optionally with the separately
identified Cordier 2021 ethane supplement. No global mutable cache is used.
"""
function read_database_pcsaft(q::NamedTuple)
    dir = get(q,:database_dir,DEFAULT_DB)
    db = NamedTuple[]
    pairs = NamedTuple[]
    _read_species!(db,joinpath(dir,COMPOUND_FILE))
    _read_pairs!(pairs,joinpath(dir,PAIR_FILE))
    supplement = get(q,:include_ethane,false)
    supplement isa Bool || throw(ArgumentError("include_ethane must be Boolean"))
    if supplement
        _read_species!(db,joinpath(SUPPLEMENT,"cordier2021_ethane.data"))
        _read_pairs!(pairs,joinpath(SUPPLEMENT,"cordier2021_interactions.data"))
    end
    isempty(db) && throw(ArgumentError("empty compound database"))
    return (converged=true,compdatabase=db,compdatabase_interac=pairs,
            include_ethane=supplement)
end

function _database(q)
    if haskey(q,:database)
        return q.database
    end
    return read_database_pcsaft(q)
end

function _lookup(db,names)
    return map(names) do name
        j = findfirst(r -> r.name == name,db.compdatabase)
        j === nothing && throw(ArgumentError("compound $name absent from selected database"))
        db.compdatabase[j]
    end
end

function extract_species_prop(q::NamedTuple)
    names = _names(q.species)
    records = _lookup(_database(q),names)
    props = [(name=r.name,x=-99.0,molmass=r.molmass,numseg=r.numseg,
              segdiam=r.segdiam,segenerg=r.segenerg,assoflag=-99,
              assenerg=-99.0,assvol=-99.0) for r in records]
    return (converged=true,species_prop=props,
            molmass=[r.molmass for r in records],
            numseg=[r.numseg for r in records],
            segdiam=[r.segdiam for r in records],
            segenerg=[r.segenerg for r in records])
end

function _pair_matrices(names,db)
    n = length(names)
    length(unique(names)) == n || throw(ArgumentError("duplicate species in mixture"))
    a = zeros(n,n)
    b = zeros(n,n)
    for i in 1:n, j in i+1:n
        key = _pairkey(names[i],names[j])
        hits = filter(r -> _pairkey(r.name1,r.name2) == key,db.compdatabase_interac)
        length(hits) == 1 ||
            throw(ArgumentError("missing or duplicate interaction for $(names[i]) and $(names[j])"))
        r = hits[1]
        a[i,j] = a[j,i] = r.a
        b[i,j] = b[j,i] = r.b
    end
    return a,b
end

function interaction_parameters(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    names = _names(q.species)
    db = _database(q)
    _lookup(db,names)
    a,b = _pair_matrices(names,db)
    return (converged=true,k_ij=a .+ (1e-4*T).*b,a=a,b=b)
end

function _named_model(q; allow_k=false)
    names = _names(q.species)
    db = _database(q)
    records = _lookup(db,names)
    all(r -> r.assoflag == 0,records) ||
        throw(ArgumentError("association terms are unfinished in the source"))
    n = length(names)
    normalized = get(q,:normized_xi_sum,true)
    normalized isa Bool || throw(ArgumentError("normized_xi_sum must be Boolean"))
    x = _composition(q.x,n; normalized=normalized)
    if allow_k && haskey(q,:k_ij)
        a = _matrix(q.k_ij,n,"k_ij")
        b = zeros(n,n)
    else
        a,b = _pair_matrices(names,db)
    end
    p = _parameters([r.numseg for r in records],
                    [r.segdiam for r in records],
                    [r.segenerg for r in records],
                    [1000*r.molmass for r in records],
                    a,TITAN;slope=1e-4 .* b)
    return names,x,p
end