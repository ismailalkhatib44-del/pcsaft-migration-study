const DATA_DIR = normpath(joinpath(@__DIR__,"..","DATABASE_PCSAFT"))
const COMPONENT_FILE = "COMPOUNDS_DATA_PC-SAFT_withASSO.data"
const INTERACTION_FILE = "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"

struct Component
    name::String
    molmass::Float64
    numseg::Float64
    segdiam::Float64
    segenerg::Float64
    assoflag::Int
    assenerg::Float64
    assvol::Float64
    ref::String
end

struct Interaction
    name1::String
    name2::String
    a::Float64
    b::Float64
    ref::String
end

struct Database
    compounds::Vector{Component}
    pairs::Vector{Interaction}
end

_pair(a,b) = a < b ? (a,b) : (b,a)
_number(s) = parse(Float64,replace(String(s),'D'=>'E','d'=>'e'))

function _read_database(dir)
    comps = Component[]
    pairs = Interaction[]
    names = Set{String}()
    keys_seen = Set{Tuple{String,String}}()
    for line in eachline(joinpath(dir,COMPONENT_FILE))
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        row = split(s; limit=9)
        length(row) >= 5 || throw(ArgumentError("malformed compound record"))
        name = String(row[1])
        name in names && throw(ArgumentError("duplicate compound $name"))
        push!(names,name)
        mass,m,sig,en = _number.(row[2:5])
        all(t -> isfinite(t) && t > 0,(mass,m,sig,en)) ||
            throw(ArgumentError("invalid compound parameters for $name"))
        if length(row) >= 8 && tryparse(Int,row[6]) !== nothing
            flag = parse(Int,row[6])
            ae,av = _number(row[7]),_number(row[8])
            ref = length(row) == 9 ? String(row[9]) : ""
        else
            flag,ae,av = 0,0.0,0.0
            ref = join(row[6:end]," ")
        end
        flag in (0,1) && isfinite(ae) && isfinite(av) ||
            throw(ArgumentError("invalid association metadata"))
        push!(comps,Component(name,mass,m,sig,en,flag,ae,av,ref))
    end
    isempty(comps) && throw(ArgumentError("empty component database"))
    for line in eachline(joinpath(dir,INTERACTION_FILE))
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        row = split(s; limit=5)
        length(row) >= 4 || throw(ArgumentError("malformed interaction record"))
        n1,n2 = String(row[1]),String(row[2])
        key = _pair(n1,n2)
        key in keys_seen && throw(ArgumentError("duplicate interaction $key"))
        n1 != n2 || throw(ArgumentError("self-interaction must be omitted"))
        push!(keys_seen,key)
        a,b = _number(row[3]),_number(row[4])
        isfinite(a) && isfinite(b) || throw(ArgumentError("nonfinite interaction"))
        push!(pairs,Interaction(n1,n2,a,b,length(row)==5 ? String(row[5]) : ""))
    end
    return Database(comps,pairs)
end

# Explicitly selected supplement for the ternary example. The source database
# itself contains only the two rows in DATABASE_PCSAFT.
function cordier_database()
    db = _read_database(DATA_DIR)
    ref = "Cordier et al. (2021), p. 4, Table 1 and adjacent text"
    push!(db.compounds,Component("C2H6",0.0300690,1.6114,3.5245,190.9926,
                                 0,0.0,0.0,ref))
    push!(db.pairs,Interaction("C2H6","N2",0.07,0.0,ref))
    push!(db.pairs,Interaction("C2H6","CH4",0.00,0.0,ref))
    return db
end

function _database(q)
    db = get(q,:database,nothing)
    db isa Database && return db
    (db === :cordier || db == "cordier") && return cordier_database()
    db === nothing || throw(ArgumentError("unknown database selection"))
    return _read_database(get(q,:database_dir,DATA_DIR))
end

_component_record(c) = (name=c.name,molmass=c.molmass,numseg=c.numseg,
    segdiam=c.segdiam,segenerg=c.segenerg,assoflag=c.assoflag,
    assenerg=c.assenerg,assvol=c.assvol,ref=c.ref)

_interaction_record(c) = (name1=c.name1,name2=c.name2,a=c.a,b=c.b,ref=c.ref)

function read_database_pcsaft(q::NamedTuple)
    db = _database(q)
    return (converged=true,compdatabase=_component_record.(db.compounds),
            compdatabase_interac=_interaction_record.(db.pairs))
end

function _names(q)
    names = q.species
    (names isa AbstractVector || names isa Tuple) && !isempty(names) ||
        throw(ArgumentError("species must be a nonempty vector"))
    all(s -> s isa AbstractString && !isempty(strip(s)),names) ||
        throw(ArgumentError("invalid species name"))
    return String[strip(s) for s in names]
end

function _lookup(db,names)
    result = Component[]
    for name in names
        j = findfirst(c -> c.name == name,db.compounds)
        j === nothing && throw(ArgumentError("species $name is absent from the selected database"))
        push!(result,db.compounds[j])
    end
    return result
end

function extract_species_prop(q::NamedTuple)
    comps = _lookup(_database(q),_names(q))
    props = [(name=c.name,x=-99.0,molmass=c.molmass,numseg=c.numseg,
              segdiam=c.segdiam,segenerg=c.segenerg,assoflag=-99,
              assenerg=-99.0,assvol=-99.0) for c in comps]
    return (converged=true,species_prop=props,
            molmass=[c.molmass for c in comps],numseg=[c.numseg for c in comps],
            segdiam=[c.segdiam for c in comps],segenerg=[c.segenerg for c in comps])
end

function _named_params(q)
    names = _names(q)
    length(unique(names)) == length(names) ||
        throw(ArgumentError("repeated species in mixture"))
    db = _database(q)
    comps = _lookup(db,names)
    all(c -> c.assoflag == 0,comps) ||
        throw(ArgumentError("association terms are unsupported"))
    n = length(names)
    a = zeros(n,n)
    b = zeros(n,n)
    for i in 1:n, j in i+1:n
        key = _pair(names[i],names[j])
        index = findfirst(t -> _pair(t.name1,t.name2) == key,db.pairs)
        index === nothing && throw(ArgumentError("missing interaction for $key"))
        pair = db.pairs[index]
        a[i,j] = a[j,i] = pair.a
        b[i,j] = b[j,i] = pair.b
    end
    return _parameters([c.numseg for c in comps],[c.segdiam for c in comps],
        [c.segenerg for c in comps],[c.molmass for c in comps],a;
        b=b,units=TITAN,mass_in_kg=true)
end

function interaction_parameters(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    p = _named_params(q)
    return (converged=true,k_ij=p.a .+ 1e-4*T .* p.b,a=p.a,b=p.b)
end

function _native_input(q; lowlevel=false)
    if lowlevel && haskey(q,:species_prop)
        c = q.species_prop
        n = length(c)
        n > 0 || throw(ArgumentError("empty species_prop"))
        p = _parameters([v.numseg for v in c],[v.segdiam for v in c],
            [v.segenerg for v in c],[v.molmass for v in c],q.k_ij;
            units=TITAN,mass_in_kg=true)
        x = haskey(q,:x) ? q.x : [v.x for v in c]
    else
        p = _named_params(q)
        x = q.x
    end
    xx = _composition(x,length(p.m); normalized=!get(q,:independent_x,false))
    return p,xx
end