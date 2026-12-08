# Gross and Sadowski (2001), Table 1. Each tuple is one polynomial order.
const AC = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)
const BC = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

function univ_cst(q::NamedTuple)
    a = [AC[j][i] for i in 1:3, j in 1:7]
    b = [BC[j][i] for i in 1:3, j in 1:7]
    return (converged=true, a=a, b=b)
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    z = Float64(v)
    isfinite(z) && z > 0 || throw(ArgumentError("$label must be finite and positive"))
    return z
end

function _vec(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real && isfinite(t), v) ||
        throw(ArgumentError("nonfinite or nonnumeric $label"))
    w = Float64[t for t in v]
    all(isfinite, w) || throw(ArgumentError("$label exceeds Float64 range"))
    return w
end

function _composition(x, n)
    z = _vec(x, "x")
    length(z) == n && n > 0 || throw(ArgumentError("composition length mismatch"))
    all(t -> 0 <= t <= 1, z) || throw(ArgumentError("invalid mole fraction"))
    s = sum(z)
    abs(s - 1) <= 1.0e-10 || throw(ArgumentError("mole fractions must sum to one"))
    return z ./ s
end

function _matrix(k, n, label)
    k isa AbstractMatrix && size(k) == (n,n) ||
        throw(ArgumentError("$label must be a square matrix of the component count"))
    all(t -> t isa Real && isfinite(t), k) ||
        throw(ArgumentError("invalid $label"))
    a = Matrix{Float64}(k)
    all(isfinite, a) || throw(ArgumentError("$label exceeds Float64 range"))
    for i in 1:n
        a[i,i] == 0 || throw(ArgumentError("$label needs a zero diagonal"))
        for j in 1:i-1
            a[i,j] == a[j,i] || throw(ArgumentError("$label must be symmetric"))
        end
    end
    return a
end

function _params(m, sigma, epsilon, masses, kij;
                 slope=nothing, rp=R, ra=R)
    ms = _vec(m, "m")
    n = length(ms)
    n > 0 || throw(ArgumentError("empty component list"))
    s = _vec(sigma, "sigma_A")
    e = _vec(epsilon, "epsilon_K")
    M = masses === nothing ? zeros(n) : _vec(masses, "molar mass")
    length(s) == n && length(e) == n && length(M) == n ||
        throw(ArgumentError("component parameter lengths differ"))
    all(t -> t > 0, ms) && all(t -> t > 0, s) && all(t -> t > 0, e) ||
        throw(ArgumentError("m, sigma and epsilon must be positive"))
    if masses !== nothing
        all(t -> t > 0, M) || throw(ArgumentError("molar masses must be positive"))
    end
    k = _matrix(kij, n, "kij")
    dk = slope === nothing ? zeros(n,n) : _matrix(slope, n, "interaction slope")
    return (m=ms, s=s, e=e, M=M, k=k, dk=dk, rp=rp, ra=ra)
end

function _explicit(m, s, e, M, k)
    masses = _vec(M, "molar_mass_g_mol") ./ 1000
    return _params(m, s, e, masses, k)
end

function _phase(v; stable=true)
    v isa AbstractString || throw(ArgumentError("phase must be a string"))
    f = lowercase(strip(v))
    f in ("vapor","v") && return :vapor
    f in ("liquid","l") && return :liquid
    stable && f == "stable" && return :stable
    throw(ArgumentError("unsupported phase $v"))
end

const DATADIR = normpath(joinpath(@__DIR__, "..", "DATABASE_PCSAFT"))
const COMPONENT_FILE = "COMPOUNDS_DATA_PC-SAFT_withASSO.data"
const INTERACTION_FILE = "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"

_num(s) = parse(Float64, replace(replace(strip(s), "D"=>"E"), "d"=>"e"))
_pair(a,b) = a <= b ? (a,b) : (b,a)

function _component(name, mass, m, s, e, flag, ae, av, ref)
    isempty(name) && throw(ArgumentError("empty species name"))
    flag in (0,1) || throw(ArgumentError("invalid association flag for $name"))
    all(isfinite, (ae,av)) || throw(ArgumentError("invalid association metadata"))
    return (name=String(name), molmass=_positive(mass,"molmass"),
            numseg=_positive(m,"numseg"), segdiam=_positive(s,"segdiam"),
            segenerg=_positive(e,"segenerg"), assoflag=Int(flag),
            assenerg=Float64(ae), assvol=Float64(av), ref=String(ref))
end

function _readcomponent(line)
    # The supplied files use a 15-character component field followed by
    # whitespace-separated numeric fields. Also accept compact edited rows.
    if length(line) >= 15 && isspace(line[15]) && !isempty(strip(line[1:15]))
        head = strip(line[1:15])
        tail = split(strip(line[16:end]); limit=8)
        if length(tail) >= 4 && tryparse(Float64,tail[1]) !== nothing
            fields = vcat([String(head)], String.(tail))
        else
            fields = String.(split(strip(line); limit=9))
        end
    else
        fields = String.(split(strip(line); limit=9))
    end
    length(fields) >= 5 || throw(ArgumentError("incomplete component row"))
    vals = _num.(fields[2:5])
    flag, ae, av = 0, 0.0, 0.0
    ref = length(fields) > 5 ? join(fields[6:end], " ") : ""
    if length(fields) >= 8 && tryparse(Int, fields[6]) !== nothing
        flag = parse(Int,fields[6])
        ae, av = _num(fields[7]), _num(fields[8])
        ref = length(fields) == 9 ? fields[9] : ""
    end
    return _component(strip(fields[1]), vals..., flag, ae, av, ref)
end

function _readpair(line)
    f = String.(split(strip(line); limit=5))
    if length(line) >= 31 && isspace(line[15]) && isspace(line[30])
        tail = split(strip(line[31:end]); limit=3)
        if length(tail) >= 2 && tryparse(Float64,tail[1]) !== nothing
            f = vcat([String(strip(line[1:15])),String(strip(line[16:30]))],
                     String.(tail))
        end
    end
    length(f) >= 4 || throw(ArgumentError("incomplete interaction row"))
    a,b = _num(f[3]), _num(f[4])
    isfinite(a) && isfinite(b) || throw(ArgumentError("invalid interaction"))
    return (name1=f[1], name2=f[2], a=a, b=b, ref=length(f) >= 5 ? f[5] : "")
end

function _rows(file, parser)
    isfile(file) || throw(ArgumentError("database file missing: $file"))
    rows = NamedTuple[]
    for (i,line) in enumerate(eachline(file))
        t = strip(line)
        (isempty(t) || startswith(t,"#")) && continue
        try
            push!(rows,parser(line))
        catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("invalid data in $file row $i: $(sprint(showerror,err))"))
        end
    end
    return rows
end

function _database(dir, supplement)
    comps = _rows(joinpath(dir,COMPONENT_FILE), _readcomponent)
    pairs = _rows(joinpath(dir,INTERACTION_FILE), _readpair)
    if supplement
        append!(comps, _rows(joinpath(DATADIR,"Cordier2021_components.data"), _readcomponent))
        append!(pairs, _rows(joinpath(DATADIR,"Cordier2021_interactions.data"), _readpair))
    end
    isempty(comps) && throw(ArgumentError("empty component database"))
    names = Set{String}()
    keys = Set{Tuple{String,String}}()
    for c in comps
        c.name in names && throw(ArgumentError("duplicate component $(c.name)"))
        push!(names,c.name)
    end
    for r in pairs
        key = _pair(r.name1,r.name2)
        key in keys && throw(ArgumentError("duplicate interaction $key"))
        r.name1 != r.name2 || throw(ArgumentError("self interaction row $key"))
        push!(keys,key)
    end
    return (converged=true,compdatabase=comps,compdatabase_interac=pairs)
end

function read_database_pcsaft(q::NamedTuple)
    return _database(get(q,:database_dir,DATADIR),get(q,:cordier2021,false))
end

function _names(q)
    hasproperty(q,:species) || throw(ArgumentError("species is required"))
    names = q.species
    (names isa AbstractVector || names isa Tuple) && !isempty(names) ||
        throw(ArgumentError("species must be a nonempty vector"))
    all(s -> s isa AbstractString && !isempty(strip(s)), names) ||
        throw(ArgumentError("invalid species name"))
    return String[strip(s) for s in names]
end

function _one_name(q)
    names = _names(q)
    length(names) == 1 || throw(ArgumentError("one compound required"))
    return names[1]
end

function _lookup(names, db)
    out = NamedTuple[]
    for name in names
        j = findfirst(c -> c.name == name, db.compdatabase)
        j === nothing && throw(ArgumentError("species $name absent from database"))
        push!(out,db.compdatabase[j])
    end
    return out
end

function extract_species_prop(q::NamedTuple)
    records = _lookup(_names(q),read_database_pcsaft(q))
    props = [(name=c.name, x=-99.0, molmass=c.molmass, numseg=c.numseg,
              segdiam=c.segdiam, segenerg=c.segenerg, assoflag=-99,
              assenerg=-99.0, assvol=-99.0) for c in records]
    return (converged=true,species_prop=props,
            molmass=[c.molmass for c in props],numseg=[c.numseg for c in props],
            segdiam=[c.segdiam for c in props],segenerg=[c.segenerg for c in props])
end

function _nativeparams(q)
    names = _names(q)
    n = length(names)
    length(unique(names)) == n || throw(ArgumentError("duplicate mixture component"))
    db = read_database_pcsaft(q)
    c = _lookup(names,db)
    all(t -> t.assoflag == 0, c) ||
        throw(ArgumentError("association terms are unavailable"))
    a = zeros(n,n)
    b = zeros(n,n)
    for i in 1:n, j in i+1:n
        key = _pair(names[i],names[j])
        ix = findfirst(r -> _pair(r.name1,r.name2) == key,db.compdatabase_interac)
        ix === nothing && throw(ArgumentError("missing interaction for $key"))
        pair = db.compdatabase_interac[ix]
        a[i,j] = a[j,i] = pair.a
        b[i,j] = b[j,i] = pair.b * 1e-4
    end
    p = _params([t.numseg for t in c],[t.segdiam for t in c],
                [t.segenerg for t in c],[t.molmass for t in c],a;
                slope=b,rp=RP_TITAN,ra=R_TITAN)
    return p
end

function interaction_parameters(q::NamedTuple)
    p = _nativeparams(q)
    T = _positive(q.T_K,"T_K")
    return (converged=true,k_ij=p.k .+ T .* p.dk,a=copy(p.k),b=p.dk .* 1e4)
end

function alkane_parameters(q::NamedTuple)
    M = _positive(q.molar_mass_g_mol,"molar_mass_g_mol")
    M >= 16.043 || throw(ArgumentError("Appendix B starts at methane"))
    u = (M-16.043)/M
    v = u*(M-2*16.043)/M
    s = 3.7039-0.3226*u+0.6907*v
    ratio = 0.06233-0.02236*u-0.01563*v
    e = 150.03+80.68*u+38.96*v
    return (converged=true,sigma_A=s,m=ratio*M,m_over_M=ratio,epsilon_K=e)
end