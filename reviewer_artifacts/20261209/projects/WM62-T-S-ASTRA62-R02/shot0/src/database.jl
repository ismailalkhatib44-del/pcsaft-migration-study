const DATABASE_DIR = normpath(joinpath(@__DIR__, "..", "DATABASE_PCSAFT"))
const COMPOUND_FILE = "COMPOUNDS_DATA_PC-SAFT_withASSO.data"
const INTERACTION_FILE = "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"

function _rows(path)
    _require(isfile(path),"missing PC-SAFT data file $path")
    rows = Vector{Vector{String}}()
    for line in eachline(path)
        text = strip(line)
        (isempty(text) || startswith(text,"#")) && continue
        push!(rows,String.(split(text)))
    end
    return rows
end

function _number(s)
    v = tryparse(Float64,replace(s,'D'=>'E','d'=>'e'))
    _require(v !== nothing && isfinite(v),"invalid numeric data field $s")
    return v
end

function _read_database(dir, dataset)
    comps = NamedTuple[]
    pairs = NamedTuple[]
    file = joinpath(dir,COMPOUND_FILE)
    if !isfile(file)
        file = joinpath(dir,"COMPOUNDS_DATA_PC-SAFT.data")
    end
    for row in _rows(file)
        _require(length(row) >= 5,"incomplete compound record")
        name = row[1]
        mass,m,s,e = _number.(row[2:5])
        _require(min(mass,m,s,e) > 0,"invalid parameters for $name")
        flag = 0
        energy = 0.0
        volume = 0.0
        start = 6
        if length(row) >= 8 && tryparse(Int,row[6]) !== nothing &&
           tryparse(Float64,row[7]) !== nothing && tryparse(Float64,row[8]) !== nothing
            flag = parse(Int,row[6])
            energy = _number(row[7])
            volume = _number(row[8])
            start = 9
        end
        ref = join(row[start:end]," ")
        push!(comps,(name=name,molmass=mass,numseg=m,segdiam=s,segenerg=e,
                     assoflag=flag,assenerg=energy,assvol=volume,ref=ref))
    end
    for row in _rows(joinpath(dir,INTERACTION_FILE))
        _require(length(row) >= 4,"incomplete interaction record")
        push!(pairs,(name1=row[1],name2=row[2],a=_number(row[3]),
                     b=_number(row[4]),ref=join(row[5:end]," ")))
    end
    # Independent, explicitly selected supplement from Cordier et al. 2021,
    # Table 1 and the interaction parameters in section 2.
    if dataset == :cordier2021
        push!(comps,(name="C2H6",molmass=0.0300690,numseg=1.6114,
                     segdiam=3.5245,segenerg=190.9926,assoflag=0,
                     assenerg=0.0,assvol=0.0,ref="Cordier et al. 2021, Table 1"))
        push!(pairs,(name1="C2H6",name2="N2",a=0.07,b=0.0,
                     ref="Cordier et al. 2021, section 2"))
        push!(pairs,(name1="C2H6",name2="CH4",a=0.0,b=0.0,
                     ref="Cordier et al. 2021, section 2"))
    elseif dataset != :source
        throw(ArgumentError("dataset must be :source or :cordier2021"))
    end
    _require(!isempty(comps),"empty compound database")
    names = [d.name for d in comps]
    _require(length(unique(names)) == length(names),"duplicate compound record")
    seen = Set{Tuple{String,String}}()
    for p in pairs
        key = minmax(p.name1,p.name2)
        _require(p.name1 != p.name2,"self-interaction records are not permitted")
        _require(!(key in seen),"duplicate interaction for $(p.name1) and $(p.name2)")
        push!(seen,key)
    end
    return (compdatabase=comps,compdatabase_interac=pairs)
end

function _database(q)
    dir = String(get(q,:database_dir,DATABASE_DIR))
    dataset = Symbol(get(q,:dataset,:source))
    return _read_database(dir,dataset)
end

function read_database_pcsaft(q::NamedTuple)
    return merge((converged=true,),_database(q))
end

function _names(q)
    names = q.species
    _require(names isa AbstractVector || names isa Tuple,"species must be a vector")
    _require(!isempty(names),"empty species list")
    _require(all(s -> s isa AbstractString,names),"species names must be strings")
    return [String(strip(s)) for s in names]
end

function _lookup(db,names)
    return map(names) do name
        j = findfirst(r -> r.name == name,db.compdatabase)
        _require(j !== nothing,"unknown PC-SAFT compound $name")
        db.compdatabase[j]
    end
end

function extract_species_prop(q::NamedTuple)
    names = _names(q)
    records = _lookup(_database(q),names)
    species_prop = [(name=r.name,x=-99.0,molmass=r.molmass,numseg=r.numseg,
                     segdiam=r.segdiam,segenerg=r.segenerg,assoflag=-99,
                     assenerg=-99.0,assvol=-99.0) for r in records]
    return (converged=true,species_prop=species_prop,
            molmass=[r.molmass for r in records],
            numseg=[r.numseg for r in records],
            segdiam=[r.segdiam for r in records],
            segenerg=[r.segenerg for r in records])
end

function _interaction_coefficients(db,names)
    n = length(names)
    _require(length(unique(names)) == n,"duplicate species in composition")
    a = zeros(n,n)
    b = zeros(n,n)
    for i in 1:n, j in i+1:n
        k = findfirst(db.compdatabase_interac) do p
            (p.name1 == names[i] && p.name2 == names[j]) ||
            (p.name1 == names[j] && p.name2 == names[i])
        end
        _require(k !== nothing,"missing interaction for $(names[i]) and $(names[j])")
        p = db.compdatabase_interac[k]
        a[i,j] = a[j,i] = p.a
        b[i,j] = b[j,i] = p.b
    end
    return a,b
end

function interaction_parameters(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    names = _names(q)
    db = _database(q)
    _lookup(db,names)
    a,b = _interaction_coefficients(db,names)
    return (converged=true,k_ij=a .+ (1e-4*T).*b,a=a,b=b)
end

struct NativeMixture
    names::Vector{String}
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    a::Matrix{Float64}
    b::Matrix{Float64}
end

function _mixture(q; explicit_k=false)
    names = _names(q)
    x = _composition(q.x,length(names); normalized=get(q,:normized_xi_sum,true))
    db = _database(q)
    rec = _lookup(db,names)
    _require(all(r -> r.assoflag == 0,rec),"association terms are unsupported")
    if explicit_k && haskey(q,:k_ij)
        _require(q.k_ij isa AbstractMatrix,"k_ij must be a matrix")
        a = Matrix{Float64}(q.k_ij)
        b = zeros(size(a))
    else
        a,b = _interaction_coefficients(db,names)
    end
    return NativeMixture(names,x,[r.numseg for r in rec],
                         [r.segdiam for r in rec],[r.segenerg for r in rec],
                         [1000*r.molmass for r in rec],a,b)
end

function _native_model(mix,T)
    k = mix.a .+ (1e-4*T).*mix.b
    return _model(mix.m,mix.sigma,mix.epsilon,mix.mass,k;native=true)
end

function _native_state(mix,T,P,ph; caloric=false, fixed_model=nothing)
    model = fixed_model === nothing ? _native_model(mix,T) : fixed_model
    return _state(model,T,P,mix.x,ph;caloric=caloric)
end