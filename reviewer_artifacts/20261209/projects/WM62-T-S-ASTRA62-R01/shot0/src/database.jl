const DATA_DIRECTORY = normpath(joinpath(@__DIR__,"..","DATABASE_PCSAFT"))
const COMPONENT_FILE = "COMPOUNDS_DATA_PC-SAFT_withASSO.data"
const INTERACTION_FILE = "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"

function _names(species)
    species isa AbstractVector || throw(ArgumentError("species must be a vector"))
    isempty(species) && throw(ArgumentError("at least one species is required"))
    all(s -> s isa AbstractString, species) ||
        throw(ArgumentError("species must contain strings"))
    names = [String(strip(s)) for s in species]
    all(s -> !isempty(s), names) || throw(ArgumentError("empty species name"))
    return names
end

function _data_number(s)
    v = parse(Float64,replace(replace(String(s),"D"=>"E"),"d"=>"e"))
    isfinite(v) || throw(ArgumentError("nonfinite database value"))
    return v
end

_pairkey(a,b) = a < b ? (a,b) : (b,a)

function _read_components(path)
    rows = NamedTuple[]
    seen = Set{String}()
    for (line_no,line) in enumerate(eachline(path))
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        fields = split(s; limit=9)
        length(fields) >= 5 || throw(ArgumentError("incomplete component row $line_no"))
        name = String(fields[1])
        name in seen && throw(ArgumentError("duplicate component $name"))
        push!(seen,name)
        mass,m,sig,energy = _data_number.(fields[2:5])
        all(v -> v > 0,(mass,m,sig,energy)) ||
            throw(ArgumentError("invalid component row $line_no"))
        flag = 0
        ae = 0.0
        av = 0.0
        ref = length(fields) > 5 ? join(fields[6:end]," ") : ""
        if length(fields) >= 8 && tryparse(Int,fields[6]) !== nothing &&
           tryparse(Float64,fields[7]) !== nothing && tryparse(Float64,fields[8]) !== nothing
            flag = parse(Int,fields[6])
            ae = _data_number(fields[7])
            av = _data_number(fields[8])
            ref = length(fields) == 9 ? String(fields[9]) : ""
        end
        push!(rows,(name=name,molmass=mass,numseg=m,segdiam=sig,segenerg=energy,
                    assoflag=flag,assenerg=ae,assvol=av,ref=ref))
    end
    isempty(rows) && throw(ArgumentError("empty component database"))
    return rows
end

function _read_interactions(path)
    rows = NamedTuple[]
    seen = Set{Tuple{String,String}}()
    for (line_no,line) in enumerate(eachline(path))
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        fields = split(s; limit=5)
        length(fields) >= 4 || throw(ArgumentError("incomplete interaction row $line_no"))
        a,b = String(fields[1]),String(fields[2])
        a != b || throw(ArgumentError("self interaction in database"))
        key = _pairkey(a,b)
        key in seen && throw(ArgumentError("duplicate interaction for $a and $b"))
        push!(seen,key)
        push!(rows,(name1=a,name2=b,a=_data_number(fields[3]),
                    b=_data_number(fields[4]),
                    ref=length(fields)==5 ? String(fields[5]) : ""))
    end
    return rows
end

function read_database_pcsaft(q::NamedTuple)
    dir = get(q,:database_dir,DATA_DIRECTORY)
    cf = get(q,:component_file,joinpath(dir,COMPONENT_FILE))
    kf = get(q,:interaction_file,joinpath(dir,INTERACTION_FILE))
    components = _read_components(cf)
    interactions = _read_interactions(kf)
    if get(q,:cordier2021,false)
        # Explicitly optional reconstruction of the demo's missing ethane row.
        any(r -> r.name=="C2H6",components) &&
            throw(ArgumentError("C2H6 already exists in selected database"))
        push!(components,(name="C2H6",molmass=0.0300690,numseg=1.6114,
             segdiam=3.5245,segenerg=190.9926,assoflag=0,assenerg=0.0,
             assvol=0.0,ref="Cordier et al. 2021, p. 4, Table 1 and text"))
        for (name,k) in (("N2",0.07),("CH4",0.00))
            any(r -> _pairkey(r.name1,r.name2)==_pairkey(name,"C2H6"),interactions) &&
                throw(ArgumentError("duplicate ethane interaction"))
            push!(interactions,(name1=name,name2="C2H6",a=k,b=0.0,
                                ref="Cordier et al. 2021, p. 4"))
        end
    end
    return (converged=true, compdatabase=components, compdatabase_interac=interactions)
end

function _database(q)
    return haskey(q,:database) ? q.database : read_database_pcsaft(q)
end

function _selected(db,names)
    tab = Dict(r.name => r for r in db.compdatabase)
    for name in names
        haskey(tab,name) || throw(ArgumentError("unknown PC-SAFT species $name"))
    end
    return [tab[name] for name in names]
end

function extract_species_prop(q::NamedTuple)
    names = _names(q.species)
    rows = _selected(_database(q),names)
    # Preserve the extraction routine's sentinel values. The database reader
    # separately exposes the association metadata present in the files.
    props = [(name=r.name,x=-99.0,molmass=r.molmass,numseg=r.numseg,
              segdiam=r.segdiam,segenerg=r.segenerg,assoflag=-99,
              assenerg=-99.0,assvol=-99.0) for r in rows]
    return (converged=true,species_prop=props,
            molmass=[r.molmass for r in rows],numseg=[r.numseg for r in rows],
            segdiam=[r.segdiam for r in rows],segenerg=[r.segenerg for r in rows])
end

function _interactions(db,names)
    n = length(names)
    length(unique(names)) == n || throw(ArgumentError("duplicate species in mixture"))
    a,b = zeros(n,n),zeros(n,n)
    bypair = Dict{Tuple{String,String},Tuple{Float64,Float64}}()
    for row in db.compdatabase_interac
        key = _pairkey(row.name1,row.name2)
        haskey(bypair,key) && throw(ArgumentError("duplicate interaction $key"))
        bypair[key] = (row.a,row.b)
    end
    for i in 1:n, j in 1:(i-1)
        key = _pairkey(names[i],names[j])
        haskey(bypair,key) || throw(ArgumentError("missing interaction $key"))
        aa,bb = bypair[key]
        a[i,j] = a[j,i] = aa
        b[i,j] = b[j,i] = bb
    end
    return a,b
end

function interaction_parameters(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    db = _database(q)
    names = _names(q.species)
    _selected(db,names)
    a,b = _interactions(db,names)
    return (converged=true,k_ij=a .+ (1.0e-4*T).*b,a=a,b=b)
end

function _named_parameters(q; allow_override=false)
    names = _names(q.species)
    db = _database(q)
    rows = _selected(db,names)
    any(r -> r.assoflag != 0,rows) &&
        throw(ArgumentError("association terms are unsupported"))
    length(unique(names)) == length(names) ||
        throw(ArgumentError("duplicate species in mixture"))
    if allow_override && haskey(q,:k_ij)
        a = q.k_ij
        b = zeros(length(names),length(names))
    else
        a,b = _interactions(db,names)
    end
    return _model([r.numseg for r in rows],[r.segdiam for r in rows],
                  [r.segenerg for r in rows],[1000*r.molmass for r in rows],
                  a; b=b,native=true)
end

function _named_model(q; allow_override=false)
    c = _named_parameters(q;allow_override=allow_override)
    return c,_composition(q.x,length(c.m))
end

function _native_phase(q)
    ph = get(q,:phase,"liquid")
    ph in ("liquid","vapor") ||
        throw(ArgumentError("native phase must be liquid or vapor"))
    return String(ph)
end