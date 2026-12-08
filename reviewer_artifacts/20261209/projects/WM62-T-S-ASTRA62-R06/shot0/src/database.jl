const DATA_DIRECTORY = normpath(joinpath(@__DIR__,"..","DATABASE_PCSAFT"))
const COMPONENT_FILE = "COMPOUNDS_DATA_PC-SAFT_withASSO.data"
const PAIR_FILE = "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"

_pair(a,b) = a <= b ? (a,b) : (b,a)

function _number(s)
    z = tryparse(Float64,replace(replace(String(s),"D"=>"E"),"d"=>"e"))
    _require(z !== nothing && isfinite(z),"invalid database number $s")
    return z
end

function _rows(filename)
    _require(isfile(filename),"database file not found: $filename")
    rows = Vector{Vector{String}}()
    for line in eachline(filename)
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        push!(rows,String.(split(s)))
    end
    return rows
end

function _components(file)
    result = NamedTuple[]
    for r in _rows(file)
        _require(length(r)>=5,"incomplete component data row")
        mass,m,d,e = _number.(r[2:5])
        _require(min(mass,m,d,e)>0,"invalid component parameters for $(r[1])")
        assoc = length(r)>=8 && tryparse(Int,r[6]) !== nothing &&
                tryparse(Float64,r[7]) !== nothing && tryparse(Float64,r[8]) !== nothing
        flag = assoc ? parse(Int,r[6]) : 0
        ae = assoc ? _number(r[7]) : 0.0
        av = assoc ? _number(r[8]) : 0.0
        ref = join(r[(assoc ? 9 : 6):end]," ")
        push!(result,(name=r[1],molmass=mass,numseg=m,segdiam=d,segenerg=e,
                      assoflag=flag,assenerg=ae,assvol=av,ref=ref))
    end
    return result
end

function _interactions(file)
    result = NamedTuple[]
    for r in _rows(file)
        _require(length(r)>=4,"incomplete interaction data row")
        push!(result,(name1=r[1],name2=r[2],a=_number(r[3]),b=_number(r[4]),
                      ref=join(r[5:end]," ")))
    end
    return result
end

function _database(q; supplement=false)
    dir = get(q,:database_dir,DATA_DIRECTORY)
    _require(dir isa AbstractString,"database_dir must be a directory name")
    comp = _components(joinpath(dir,COMPONENT_FILE))
    pairs = _interactions(joinpath(dir,PAIR_FILE))
    usepaper = get(q,:include_paper,supplement && !haskey(q,:database_dir))
    _require(usepaper isa Bool,"include_paper must be Boolean")
    if usepaper
        append!(comp,_components(joinpath(DATA_DIRECTORY,"Cordier2021_components.data")))
        append!(pairs,_interactions(joinpath(DATA_DIRECTORY,"Cordier2021_interactions.data")))
    end
    seen = Set{Tuple{String,String}}()
    for r in pairs
        key = _pair(r.name1,r.name2)
        _require(!(key in seen),"duplicate binary interaction for $key")
        push!(seen,key)
    end
    names = [r.name for r in comp]
    _require(length(unique(names))==length(names),"duplicate species in database")
    return (compdatabase=comp,compdatabase_interac=pairs)
end

function read_database_pcsaft(q::NamedTuple)
    db = _database(q)
    return (converged=true,compdatabase=db.compdatabase,
            compdatabase_interac=db.compdatabase_interac)
end

function _names(q)
    _require(haskey(q,:species),"species is required")
    ss = q.species
    _require(ss isa AbstractVector || ss isa Tuple,"species must be a vector of names")
    _require(!isempty(ss) && all(s -> s isa AbstractString,ss),"invalid species names")
    names = [String(strip(s)) for s in ss]
    _require(all(s -> !isempty(s),names),"empty compound name")
    return names
end

function _lookup(db,names)
    result = NamedTuple[]
    for name in names
        i = findfirst(r -> r.name==name,db.compdatabase)
        _require(i !== nothing,"species $name is absent from the selected database")
        push!(result,db.compdatabase[i])
    end
    return result
end

function extract_species_prop(q::NamedTuple)
    names = _names(q)
    props = _lookup(_database(q;supplement=true),names)
    species_prop = [(name=r.name,x=-99.0,molmass=r.molmass,numseg=r.numseg,
                     segdiam=r.segdiam,segenerg=r.segenerg,assoflag=-99,
                     assenerg=-99.0,assvol=-99.0) for r in props]
    return (converged=true,species_prop=species_prop,
            molmass=[r.molmass for r in props],numseg=[r.numseg for r in props],
            segdiam=[r.segdiam for r in props],segenerg=[r.segenerg for r in props])
end

function _named_data(q)
    names = _names(q)
    _require(length(unique(names))==length(names),"duplicate species in mixture")
    db = _database(q;supplement=true)
    props = _lookup(db,names)
    _require(all(r -> r.assoflag==0,props),"association terms are unsupported")
    n = length(names)
    aa,bb = zeros(n,n),zeros(n,n)
    if haskey(q,:k_ij)
        aa = _matrix(q.k_ij,n)
    else
        for i in 1:n, j in i+1:n
            key = _pair(names[i],names[j])
            k = findfirst(r -> _pair(r.name1,r.name2)==key,db.compdatabase_interac)
            _require(k !== nothing,"missing binary interaction for $key")
            row = db.compdatabase_interac[k]
            aa[i,j] = aa[j,i] = row.a
            bb[i,j] = bb[j,i] = row.b
        end
    end
    return (names=names,props=props,a=aa,b=bb,
            m=[r.numseg for r in props],s=[r.segdiam for r in props],
            e=[r.segenerg for r in props],mass=[1000*r.molmass for r in props])
end

_kij(data,T) = data.a .+ (1e-4*T).*data.b

function _named_model(data,T)
    return _model(data.m,data.s,data.e,data.mass,_kij(data,T);native=true)
end

function interaction_parameters(q::NamedTuple)
    d = _named_data(q)
    T = _positive(q.T_K,"T_K")
    return (converged=true,k_ij=_kij(d,T),a=d.a,b=d.b)
end

function _mixture(q)
    data = _named_data(q)
    x = _composition(q.x,length(data.names))
    return data,x
end

function _native_phase(q)
    return _phase(get(q,:phase,"liquid");stable=false)
end