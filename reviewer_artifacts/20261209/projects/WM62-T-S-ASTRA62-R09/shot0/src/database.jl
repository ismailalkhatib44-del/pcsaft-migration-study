const DATA_DIR = joinpath(dirname(@__DIR__),"DATABASE_PCSAFT")
const COMP_FILE = "COMPOUNDS_DATA_PC-SAFT_withASSO.data"
const INTER_FILE = "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"

const Component = NamedTuple{
    (:name,:molmass,:numseg,:segdiam,:segenerg,:assoflag,:assenerg,:assvol,:ref),
    Tuple{String,Float64,Float64,Float64,Float64,Int,Float64,Float64,String}}
const Interaction = NamedTuple{
    (:name1,:name2,:a,:b,:ref),Tuple{String,String,Float64,Float64,String}}

_number(s) = parse(Float64,replace(replace(s,"D"=>"E"),"d"=>"e"))
_pair(a,b) = a < b ? (a,b) : (b,a)

function _read_components!(rows,path)
    isfile(path) || throw(ArgumentError("missing component database $path"))
    for (i,line) in enumerate(eachline(path))
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        w = split(s)
        length(w) >= 5 || throw(ArgumentError("invalid component row $i in $path"))
        name = String(w[1])
        any(r -> r.name == name,rows) &&
            throw(ArgumentError("duplicate component $name"))
        M,m,sig,en = _number.(w[2:5])
        all(v -> isfinite(v) && v > 0,(M,m,sig,en)) ||
            throw(ArgumentError("invalid parameters for $name"))
        flag = 0
        ae = av = 0.0
        startref = 6
        if length(w) >= 8 && tryparse(Int,w[6]) !== nothing
            flag = parse(Int,w[6])
            ae,av = _number.(w[7:8])
            startref = 9
        end
        ref = join(w[startref:end]," ")
        push!(rows,Component((name,M,m,sig,en,flag,ae,av,ref)))
    end
    rows
end

function _read_interactions!(rows,path)
    isfile(path) || throw(ArgumentError("missing interaction database $path"))
    for (i,line) in enumerate(eachline(path))
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        w = split(s)
        length(w) >= 4 || throw(ArgumentError("invalid interaction row $i in $path"))
        a,b = String(w[1]),String(w[2])
        a != b || throw(ArgumentError("self interaction $a is fixed at zero"))
        any(r -> _pair(r.name1,r.name2) == _pair(a,b),rows) &&
            throw(ArgumentError("duplicate interaction $a/$b"))
        k0,k1 = _number.(w[3:4])
        all(isfinite,(k0,k1)) || throw(ArgumentError("nonfinite interaction $a/$b"))
        push!(rows,Interaction((a,b,k0,k1,join(w[5:end]," "))))
    end
    rows
end

function read_database_pcsaft(q::NamedTuple)
    dir = String(get(q,:data_dir,DATA_DIR))
    comps = _read_components!(Component[],joinpath(dir,COMP_FILE))
    pairs = _read_interactions!(Interaction[],joinpath(dir,INTER_FILE))
    if get(q,:include_ethane,false)
        _read_components!(comps,joinpath(DATA_DIR,"Cordier2021_components.data"))
        _read_interactions!(pairs,joinpath(DATA_DIR,"Cordier2021_interactions.data"))
    end
    isempty(comps) && throw(ArgumentError("empty component database"))
    (converged=true,compdatabase=comps,compdatabase_interac=pairs)
end

function _names(q)
    hasproperty(q,:species) || throw(ArgumentError("species is required"))
    s = q.species
    (s isa AbstractVector || s isa Tuple) ||
        throw(ArgumentError("species must be a vector of names"))
    names = String[strip(String(t)) for t in s]
    !isempty(names) && all(t -> !isempty(t),names) ||
        throw(ArgumentError("empty species name or list"))
    names
end

function _database(q,names)
    hasproperty(q,:database) && return q.database
    supplement = get(q,:include_ethane,!hasproperty(q,:data_dir) && "C2H6" in names)
    read_database_pcsaft((data_dir=get(q,:data_dir,DATA_DIR),include_ethane=supplement))
end

function _selected(db,names)
    rows = Component[]
    for name in names
        i = findfirst(r -> r.name == name,db.compdatabase)
        i === nothing && throw(ArgumentError("unknown EOS component $name"))
        push!(rows,db.compdatabase[i])
    end
    rows
end

function extract_species_prop(q::NamedTuple)
    names = _names(q)
    rows = _selected(_database(q,names),names)
    prop = [(name=r.name,x=-99.0,molmass=r.molmass,numseg=r.numseg,
             segdiam=r.segdiam,segenerg=r.segenerg,assoflag=-99,
             assenerg=-99.0,assvol=-99.0) for r in rows]
    (converged=true,species_prop=prop,
     molmass=[r.molmass for r in rows],numseg=[r.numseg for r in rows],
     segdiam=[r.segdiam for r in rows],segenerg=[r.segenerg for r in rows])
end

function _pair_matrices(db,names)
    n = length(names)
    length(unique(names)) == n || throw(ArgumentError("duplicate species"))
    a,b = zeros(n,n),zeros(n,n)
    for i in 1:n, j in 1:i-1
        key = _pair(names[i],names[j])
        found = findall(r -> _pair(r.name1,r.name2) == key,db.compdatabase_interac)
        length(found) == 1 ||
            throw(ArgumentError("missing or ambiguous interaction for $(names[i])/$(names[j])"))
        row = db.compdatabase_interac[only(found)]
        a[i,j] = a[j,i] = row.a
        b[i,j] = b[j,i] = row.b
    end
    a,b
end

function interaction_parameters(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    names = _names(q)
    db = _database(q,names)
    _selected(db,names)
    a,b = _pair_matrices(db,names)
    (converged=true,k_ij=a .+ (1e-4*T).*b,a=a,b=b)
end

function _named(q)
    names = _names(q)
    db = _database(q,names)
    rows = _selected(db,names)
    all(r -> r.assoflag == 0,rows) ||
        throw(ArgumentError("association terms are unfinished in the source"))
    x = _composition(q.x,length(names); normalized=get(q,:normalize_check,true))
    if hasproperty(q,:k_ij)
        a = _matrix(q.k_ij,length(names),"k_ij")
        b = zeros(size(a))
    else
        a,b = _pair_matrices(db,names)
    end
    p = _parameters([r.numseg for r in rows],[r.segdiam for r in rows],
                    [r.segenerg for r in rows],[1000*r.molmass for r in rows],
                    a;slope=1e-4 .* b)
    names,x,p
end