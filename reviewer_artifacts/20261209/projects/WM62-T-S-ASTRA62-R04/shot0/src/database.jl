const DB_DIR = normpath(joinpath(@__DIR__,"..","DATABASE_PCSAFT"))
const DATA_DIR = normpath(joinpath(@__DIR__,"..","data"))
const DB_COMP = "COMPOUNDS_DATA_PC-SAFT_withASSO.data"
const DB_INTER = "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"

_num(s) = parse(Float64,replace(String(s),'D'=>'E','d'=>'e'))

function _rows(path)
    isfile(path) || throw(ArgumentError("missing PC-SAFT data file $path"))
    return [strip(line) for line in readlines(path)
            if !isempty(strip(line)) && !startswith(strip(line),"#")]
end

function _components(path)
    records = NamedTuple[]
    for row in _rows(path)
        fields = split(row;limit=6)
        _require(length(fields)>=5,"invalid compound row in $path")
        name = String(fields[1])
        M,m,s,e = _num.(fields[2:5])
        _require(all(t -> isfinite(t) && t>0,(M,m,s,e)),"invalid parameters for $name")
        flag,energy,vol = 0,0.0,0.0
        ref = length(fields)==6 ? String(fields[6]) : ""
        tail = split(ref;limit=4)
        if length(tail)>=3 && !isnothing(tryparse(Int,tail[1])) &&
           !isnothing(tryparse(Float64,tail[2])) && !isnothing(tryparse(Float64,tail[3]))
            flag,energy,vol = parse(Int,tail[1]),_num(tail[2]),_num(tail[3])
            ref = length(tail)==4 ? String(tail[4]) : ""
        end
        push!(records,(name=name,molmass=M,numseg=m,segdiam=s,segenerg=e,
                       assoflag=flag,assenerg=energy,assvol=vol,ref=ref))
    end
    return records
end

function _pairs(path)
    records = NamedTuple[]
    for row in _rows(path)
        fields = split(row;limit=5)
        _require(length(fields)>=4,"invalid interaction row in $path")
        n1,n2 = String(fields[1]),String(fields[2])
        a,b = _num(fields[3]),_num(fields[4])
        _require(isfinite(a) && isfinite(b),"nonfinite interaction coefficient")
        ref = length(fields)==5 ? String(fields[5]) : ""
        push!(records,(name1=n1,name2=n2,a=a,b=b,ref=ref))
    end
    return records
end

_pairkey(a,b) = a <= b ? (a,b) : (b,a)

function _verify_db(comp,pairs)
    names = Set{String}()
    for r in comp
        _require(!(r.name in names),"duplicate component $(r.name)")
        push!(names,r.name)
    end
    _require(!isempty(names),"empty compound database")
    seen = Set{Tuple{String,String}}()
    for r in pairs
        key = _pairkey(r.name1,r.name2)
        _require(!(key in seen),"duplicate or reversed interaction pair $key")
        _require(r.name1 != r.name2,"diagonal interaction records are unnecessary")
        push!(seen,key)
    end
    return (converged=true,compdatabase=comp,compdatabase_interac=pairs)
end

function _protocol_db()
    comp = NamedTuple[]
    pairs = NamedTuple[]
    for row in readlines(joinpath(DATA_DIR,"component_parameters.csv"))[2:end]
        isempty(strip(row)) && continue
        a = split(row,',')
        push!(comp,(name=String(a[1]),molmass=_num(a[2])/1000,
                    numseg=_num(a[3]),segdiam=_num(a[4]),segenerg=_num(a[5]),
                    assoflag=0,assenerg=_num(a[7]),assvol=_num(a[6]),ref=String(a[8])))
    end
    for row in readlines(joinpath(DATA_DIR,"binary_parameters.csv"))[2:end]
        isempty(strip(row)) && continue
        a = split(row,',')
        push!(pairs,(name1=String(a[1]),name2=String(a[2]),a=_num(a[3]),
                     b=0.0,ref=String(a[4])*" "*String(a[5])))
    end
    return _verify_db(comp,pairs)
end

"""
    read_database_pcsaft(q)

Read the supplied raw slice by default. Set catalog="cordier" to append
the documented ethane supplement, or catalog="protocol" for the separate
explicit-parameter study fixtures. A custom data_dir can replace the slice.
"""
function read_database_pcsaft(q::NamedTuple)
    catalog = String(get(q,:catalog,"source"))
    _require(catalog in ("source","cordier","protocol"),"unknown database catalog")
    catalog == "protocol" && return _protocol_db()
    dir = String(get(q,:data_dir,DB_DIR))
    file = joinpath(dir,DB_COMP)
    if !isfile(file) && isfile(joinpath(dir,"COMPOUNDS_DATA_PC-SAFT.data"))
        file = joinpath(dir,"COMPOUNDS_DATA_PC-SAFT.data")
    end
    comp = _components(file)
    pairs = _pairs(joinpath(dir,DB_INTER))
    if catalog=="cordier"
        append!(comp,_components(joinpath(DATA_DIR,"cordier_components.data")))
        append!(pairs,_pairs(joinpath(DATA_DIR,"cordier_interactions.data")))
    end
    return _verify_db(comp,pairs)
end

function _names(q)
    v = q.species
    _require(v isa AbstractVector || v isa Tuple,"species must be a vector of names")
    _require(!isempty(v) && all(t -> t isa AbstractString && !isempty(strip(t)),v),
             "species names must be nonempty strings")
    return [String(strip(t)) for t in v]
end

function _database(q,names)
    if haskey(q,:database)
        return q.database
    end
    if haskey(q,:catalog) || haskey(q,:data_dir)
        return read_database_pcsaft(q)
    end
    # Only the missing ethane demo inputs use the accompanying paper.
    cat = "C2H6" in names ? "cordier" : "source"
    return read_database_pcsaft((catalog=cat,))
end

function _select(db,names)
    records = NamedTuple[]
    for name in names
        i = findfirst(r -> r.name==name,db.compdatabase)
        isnothing(i) && throw(ArgumentError("species $name is absent from the selected database"))
        push!(records,db.compdatabase[i])
    end
    return records
end

function extract_species_prop(q::NamedTuple)
    names = _names(q)
    records = _select(_database(q,names),names)
    props = [(name=r.name,x=-99.0,molmass=r.molmass,numseg=r.numseg,
              segdiam=r.segdiam,segenerg=r.segenerg,assoflag=-99,
              assenerg=-99.0,assvol=-99.0) for r in records]
    return (converged=true,species_prop=props,
            name=names,molmass=[r.molmass for r in records],
            numseg=[r.numseg for r in records],segdiam=[r.segdiam for r in records],
            segenerg=[r.segenerg for r in records])
end

function _interaction_coefficients(db,names)
    n = length(names)
    a,b = zeros(n,n),zeros(n,n)
    for i in 1:n, j in i+1:n
        key = _pairkey(names[i],names[j])
        idx = findfirst(r -> _pairkey(r.name1,r.name2)==key,db.compdatabase_interac)
        isnothing(idx) && throw(ArgumentError("missing interaction parameters for $key"))
        r = db.compdatabase_interac[idx]
        a[i,j] = a[j,i] = r.a
        b[i,j] = b[j,i] = r.b*1.0e-4
    end
    return a,b
end

function interaction_parameters(q::NamedTuple)
    names = _names(q)
    db = _database(q,names)
    _select(db,names)
    T = _positive(q.T_K,"T_K")
    a,b = _interaction_coefficients(db,names)
    return (converged=true,k_ij=a .+ T .* b,a=a,b=b .* 1e4)
end

function _named(q)
    names = _names(q)
    _require(length(unique(names))==length(names),"duplicate component in mixture")
    x = _composition(q.x,length(names))
    if haskey(q,:species_prop)
        r = q.species_prop
        _require(length(r)==length(names),"species_prop has incorrect length")
        _require(all(i -> strip(r[i].name)==names[i],eachindex(names)),
                 "species_prop order must agree with species")
        _require(haskey(q,:k_ij),"custom species_prop requires k_ij")
        a,b = q.k_ij,zeros(length(names),length(names))
    else
        db = _database(q,names)
        r = _select(db,names)
        if haskey(q,:k_ij)
            a,b = q.k_ij,zeros(length(names),length(names))
        else
            a,b = _interaction_coefficients(db,names)
        end
    end
    _require(all(t -> get(t,:assoflag,0) in (0,-99),r),
             "association terms are unavailable")
    f = _fluid([t.numseg for t in r],[t.segdiam for t in r],
               [t.segenerg for t in r],[t.molmass for t in r],a;
               slope=b,native=true)
    return f,x,names
end