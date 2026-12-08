const DATA_DIR = joinpath(dirname(@__DIR__),"DATABASE_PCSAFT")
const COMPOUND_FILE = "COMPOUNDS_DATA_PC-SAFT_withASSO.data"
const INTERACTION_FILE = "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"

function _data_lines(path)
    isfile(path) || throw(ArgumentError("missing PC-SAFT data file $path"))
    return [strip(line) for line in eachline(path)
            if !isempty(strip(line)) && !startswith(strip(line),"#")]
end

function _number(s)
    v = parse(Float64,replace(replace(s,'D'=>'E'),'d'=>'e'))
    isfinite(v) || throw(ArgumentError("nonfinite database value"))
    return v
end

function _compound(line)
    f = split(line)
    length(f)>=5 || throw(ArgumentError("incomplete compound record"))
    name = String(f[1])
    M,m,s,e = _number.(f[2:5])
    all(v -> v>0,(M,m,s,e)) || throw(ArgumentError("invalid parameters for $name"))
    flag = 0
    energy = 0.0
    volume = 0.0
    firstref = 6
    if length(f)>=8 && f[6] in ("0","1")
        flag = parse(Int,f[6])
        energy = _number(f[7])
        volume = _number(f[8])
        firstref = 9
    end
    ref = firstref<=length(f) ? join(f[firstref:end]," ") : ""
    return (name=name,molmass=M,numseg=m,segdiam=s,segenerg=e,
            assoflag=flag,assenerg=energy,assvol=volume,ref=ref)
end

function _interaction(line)
    f = split(line)
    length(f)>=4 || throw(ArgumentError("incomplete interaction record"))
    a,b = _number(f[3]),_number(f[4])
    return (name1=String(f[1]),name2=String(f[2]),a=a,b=b,
            ref=length(f)>4 ? join(f[5:end]," ") : "")
end

_pair(a,b) = a<b ? (a,b) : (b,a)

function _database(comp,inter)
    names = Set{String}()
    for c in comp
        c.name in names && throw(ArgumentError("duplicate compound $(c.name)"))
        push!(names,c.name)
    end
    pairs = Set{Tuple{String,String}}()
    for v in inter
        v.name1==v.name2 && throw(ArgumentError("self interaction record"))
        k = _pair(v.name1,v.name2)
        k in pairs && throw(ArgumentError("duplicate interaction $k"))
        push!(pairs,k)
    end
    return (converged=true,compdatabase=comp,compdatabase_interac=inter)
end

function read_database_pcsaft(q::NamedTuple)
    dir = get(q,:directory,DATA_DIR)
    cp = get(q,:compound_file,joinpath(dir,COMPOUND_FILE))
    ip = get(q,:interaction_file,joinpath(dir,INTERACTION_FILE))
    comp = [_compound(line) for line in _data_lines(cp)]
    inter = [_interaction(line) for line in _data_lines(ip)]
    isempty(comp) && throw(ArgumentError("empty compound database"))
    return _database(comp,inter)
end

# A separate, explicitly selectable extension for the ternary demo.
# Cordier et al. (2021), p. 4, Table 1 and surrounding text.
function titan_database(q::NamedTuple)
    db = read_database_pcsaft(q)
    comp = copy(db.compdatabase)
    inter = copy(db.compdatabase_interac)
    if !any(v -> v.name=="C2H6",comp)
        push!(comp,(name="C2H6",molmass=0.0300690,numseg=1.6114,
                    segdiam=3.5245,segenerg=190.9926,assoflag=0,
                    assenerg=0.0,assvol=0.0,ref="Cordier et al. (2021), Table 1"))
    end
    for (name,a) in (("N2",0.07),("CH4",0.0))
        if !any(v -> _pair(v.name1,v.name2)==_pair(name,"C2H6"),inter)
            push!(inter,(name1=name,name2="C2H6",a=a,b=0.0,
                         ref="Cordier et al. (2021), page 4"))
        end
    end
    return _database(comp,inter)
end

function _db(q)
    if haskey(q,:database)
        return q.database
    end
    if get(q,:include_ethane,false)
        return titan_database(q)
    end
    return read_database_pcsaft(q)
end

function _names(q)
    names = [String(strip(string(s))) for s in q.species]
    isempty(names) && throw(ArgumentError("species cannot be empty"))
    all(s -> !isempty(s),names) || throw(ArgumentError("empty compound name"))
    length(unique(names))==length(names) || throw(ArgumentError("duplicate species"))
    return names
end

function _lookup(db,names)
    return map(names) do name
        j = findfirst(c -> c.name==name,db.compdatabase)
        j === nothing && throw(ArgumentError("compound $name is absent from the selected database"))
        db.compdatabase[j]
    end
end

function extract_species_prop(q::NamedTuple)
    rows = _lookup(_db(q),_names(q))
    # Preserve the original extraction routine's undefined-field markers.
    props = [(name=c.name,x=-99.0,molmass=c.molmass,numseg=c.numseg,
              segdiam=c.segdiam,segenerg=c.segenerg,assoflag=-99,
              assenerg=-99.0,assvol=-99.0) for c in rows]
    return (converged=true,species_prop=props,
            molmass=[c.molmass for c in rows],numseg=[c.numseg for c in rows],
            segdiam=[c.segdiam for c in rows],segenerg=[c.segenerg for c in rows])
end

function _interaction_coeffs(db,names)
    n = length(names)
    a = zeros(n,n)
    b = zeros(n,n)
    for i in 1:n, j in i+1:n
        pair = _pair(names[i],names[j])
        k = findfirst(v -> _pair(v.name1,v.name2)==pair,db.compdatabase_interac)
        k === nothing && throw(ArgumentError("missing interaction parameter for $pair"))
        v = db.compdatabase_interac[k]
        a[i,j] = a[j,i] = v.a
        b[i,j] = b[j,i] = v.b
    end
    return a,b
end

function interaction_parameters(q::NamedTuple)
    names = _names(q)
    db = _db(q)
    _lookup(db,names)
    a,b = _interaction_coeffs(db,names)
    T = _positive(q.T_K,"T_K")
    return (converged=true,k_ij=a .+ b.*(1.0e-4*T),a=a,b=b)
end

function _native_data(q)
    names = _names(q)
    db = _db(q)
    rows = _lookup(db,names)
    any(c -> c.assoflag!=0,rows) &&
        throw(ArgumentError("association contributions are unsupported"))
    x = _composition(q.x)
    length(x)==length(rows) || throw(DimensionMismatch("species and x have different lengths"))
    a,b = _interaction_coeffs(db,names)
    mass = [c.molmass for c in rows]
    return (names=names,x=x,m=[c.numseg for c in rows],
            s=[c.segdiam for c in rows],e=[c.segenerg for c in rows],
            mass=mass,M=sum(x .* mass),a=a,b=b)
end

function _native_params(d,T)
    return (x=d.x,m=d.m,s=d.s,e=d.e,mass=d.mass,k=d.a .+ (1.0e-4*T).*d.b)
end