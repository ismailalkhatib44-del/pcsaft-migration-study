# Columns: polynomial index i=0:6; coefficient families 0,1,2.
const A_COEFF = [
      0.9105631445  -0.3084016918  -0.0906148351
      0.6361281449   0.1860531159   0.4527842806
      2.6861347891  -2.5030047259   0.5962700728
    -26.547362491   21.419793629   -1.7241829131
     97.759208784  -65.255885330   -4.1302112531
   -159.59154087    83.318680481   13.776631870
     91.297774084  -33.746922930   -8.6728470368
]
const B_COEFF = [
      0.7240946941  -0.5755498075   0.0976883116
      2.2382791861   0.6995095521  -0.2557574982
     -4.0025849485   3.8925673390  -9.1558561530
    -21.003576815  -17.215471648   20.642075974
     26.855641363  192.67226447   -38.804430052
    206.55133841  -161.82646165    93.626774077
   -355.60235612  -165.20769346   -29.666905585
]

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass_g::Vector{Float64}
    k0::Matrix{Float64}
    kslope::Matrix{Float64}
end

function positive_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    y = Float64(v)
    isfinite(y) && y > 0 || throw(ArgumentError("$name must be finite and positive"))
    return y
end

function composition(x, n)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    length(x) == n || throw(ArgumentError("composition and parameter dimensions differ"))
    n > 0 || throw(ArgumentError("at least one component is required"))
    z = Float64.(x)
    all(isfinite, z) && all(t -> t >= 0, z) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    s = sum(z)
    abs(s - 1.0) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one; received $s"))
    return z / s
end

function phase_name(phase; allow_stable=true)
    p = String(phase)
    allowed = allow_stable ? ("liquid", "vapor", "stable") : ("liquid", "vapor")
    p in allowed || throw(ArgumentError("phase must be one of $(join(allowed, ", "))"))
    return p
end

function make_model(m, sigma, epsilon, mass, kij; slope=nothing)
    m isa AbstractVector && sigma isa AbstractVector &&
        epsilon isa AbstractVector && mass isa AbstractVector ||
        throw(ArgumentError("component parameters must be vectors"))
    n = length(m)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(sigma) == n && length(epsilon) == n && length(mass) == n ||
        throw(ArgumentError("component parameter dimensions differ"))
    mm, ss, ee, ww = Float64.(m), Float64.(sigma), Float64.(epsilon), Float64.(mass)
    for (a, name) in ((mm, "m"), (ss, "sigma_A"),
                      (ee, "epsilon_K"), (ww, "molar_mass_g_mol"))
        all(isfinite, a) && all(t -> t > 0, a) ||
            throw(ArgumentError("$name entries must be finite and positive"))
    end
    kij isa AbstractMatrix && size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    kk = Matrix{Float64}(kij)
    ds = slope === nothing ? zeros(n, n) : Matrix{Float64}(slope)
    size(ds) == (n, n) || throw(ArgumentError("interaction slope dimensions differ"))
    all(isfinite, kk) && all(isfinite, ds) ||
        throw(ArgumentError("interaction parameters must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 && abs(ds[i, i]) <= 1e-12 ||
            throw(ArgumentError("interaction diagonals must be zero"))
        kk[i, i] = 0.0
        ds[i, i] = 0.0
        for j in 1:n
            abs(kk[i, j] - kk[j, i]) <= 1e-12 &&
                abs(ds[i, j] - ds[j, i]) <= 1e-12 ||
                throw(ArgumentError("interaction matrices must be symmetric"))
        end
    end
    return Model(mm, ss, ee, ww, kk, ds)
end

pairkey(a, b) = isless(a, b) ? (a, b) : (b, a)

function data_lines(path)
    isfile(path) || throw(ArgumentError("parameter file does not exist: $path"))
    return [strip(l) for l in readlines(path)
            if !isempty(strip(l)) && !startswith(strip(l), "#")]
end

function read_source_database(q::NamedTuple)
    compound_path = get(q, :compound_path,
        joinpath(ROOTDIR, "DATABASE_PCSAFT", "COMPOUNDS_DATA_PC-SAFT_withASSO.data"))
    interaction_path = get(q, :interaction_path,
        joinpath(ROOTDIR, "DATABASE_PCSAFT", "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"))
    db = NamedTuple[]
    seen = Set{String}()
    for l in data_lines(compound_path)
        f = split(l)
        length(f) >= 5 || throw(ArgumentError("invalid compound row: $l"))
        name = String(f[1])
        name in seen && throw(ArgumentError("duplicate compound: $name"))
        push!(seen, name)
        mass, m, sig, eps = parse.(Float64, f[2:5])
        # Both the five-parameter and supplied association-metadata formats work.
        hasasso = length(f) >= 8 && tryparse(Int, f[6]) !== nothing &&
            tryparse(Float64, f[7]) !== nothing && tryparse(Float64, f[8]) !== nothing
        flag = hasasso ? parse(Int, f[6]) : 0
        energy = hasasso ? parse(Float64, f[7]) : 0.0
        volume = hasasso ? parse(Float64, f[8]) : 0.0
        firstref = hasasso ? 9 : 6
        ref = length(f) >= firstref ? join(f[firstref:end], " ") : ""
        push!(db, (; name, molmass=mass, numseg=m, segdiam=sig, segenerg=eps,
                    assoflag=flag, assenerg=energy, assvol=volume, ref))
    end
    isempty(db) && throw(ArgumentError("empty compound database"))
    inter = NamedTuple[]
    pairs = Set{Tuple{String,String}}()
    for l in data_lines(interaction_path)
        f = split(l)
        length(f) >= 4 || throw(ArgumentError("invalid interaction row: $l"))
        n1, n2 = String(f[1]), String(f[2])
        key = pairkey(n1, n2)
        key in pairs && throw(ArgumentError("duplicate unordered interaction pair: $key"))
        push!(pairs, key)
        a, b = parse.(Float64, f[3:4])
        ref = length(f) > 4 ? join(f[5:end], " ") : ""
        push!(inter, (; name1=n1, name2=n2, a, b, ref))
    end
    return db, inter
end

function csv_parameter_database(path)
    ls = data_lines(path)
    db = NamedTuple[]
    for l in ls[2:end]
        f = split(l, ',')
        length(f) >= 7 || throw(ArgumentError("invalid parameter CSV row"))
        name = String(f[1])
        mass, m, sig, eps = parse.(Float64, f[2:5])
        vol, energy = parse.(Float64, f[6:7])
        ref = length(f) >= 8 ? String(f[8]) : ""
        push!(db, (; name, molmass=mass/1000, numseg=m, segdiam=sig,
                    segenerg=eps, assoflag=(vol != 0 || energy != 0 ? 1 : 0),
                    assenerg=energy, assvol=vol, ref))
    end
    return db
end

function selected_database(q::NamedTuple)
    s = String(get(q, :parameter_set, "source"))
    if s == "source"
        return read_source_database(q)
    elseif s == "protocol"
        db = csv_parameter_database(joinpath(ROOTDIR, "data", "component_parameters.csv"))
        inter = NamedTuple[]
        ls = data_lines(joinpath(ROOTDIR, "data", "binary_parameters.csv"))
        for l in ls[2:end]
            f = split(l, ',')
            push!(inter, (; name1=String(f[1]), name2=String(f[2]),
                           a=parse(Float64, f[3]), b=0.0, ref=String(f[4])))
        end
        return db, inter
    elseif s == "titan2021"
        db = csv_parameter_database(joinpath(ROOTDIR, "data", "titan2021_parameters.csv"))
        inter = [
            (name1="N2", name2="CH4", a=0.03, b=0.0, ref="Cordier et al. 2021"),
            (name1="N2", name2="C2H6", a=0.07, b=0.0, ref="Cordier et al. 2021"),
            (name1="CH4", name2="C2H6", a=0.00, b=0.0, ref="Cordier et al. 2021")
        ]
        return db, inter
    else
        throw(ArgumentError("parameter_set must be source, protocol, or titan2021"))
    end
end

function species_names(q::NamedTuple)
    q.species isa AbstractVector || throw(ArgumentError("species must be a vector of names"))
    all(s -> s isa AbstractString, q.species) ||
        throw(ArgumentError("species must contain strings"))
    names = strip.(String.(q.species))
    isempty(names) && throw(ArgumentError("species must not be empty"))
    length(unique(names)) == length(names) ||
        throw(ArgumentError("duplicate species names are not supported"))
    return names
end

function lookup_species(q::NamedTuple)
    names = species_names(q)
    db, inter = selected_database(q)
    props = NamedTuple[]
    for name in names
        i = findfirst(p -> p.name == name, db)
        i === nothing && throw(ArgumentError("species $name is absent from the selected database"))
        push!(props, db[i])
    end
    return names, props, inter
end

function named_inputs(q::NamedTuple; needphase=true)
    names, props, inter = lookup_species(q)
    n = length(names)
    x = composition(q.x, n)
    k0, ks = zeros(n, n), zeros(n, n)
    for i in 1:n, j in (i+1):n
        k = findfirst(p -> pairkey(p.name1, p.name2) == pairkey(names[i], names[j]), inter)
        k === nothing &&
            throw(ArgumentError("missing supplied interaction pair $(names[i]) / $(names[j])"))
        k0[i, j] = k0[j, i] = inter[k].a
        ks[i, j] = ks[j, i] = inter[k].b * 1e-4
    end
    any(p -> p.assoflag != 0, props) &&
        throw(ArgumentError("association is unfinished in the source and is unsupported"))
    mod = make_model([p.numseg for p in props], [p.segdiam for p in props],
                     [p.segenerg for p in props], [1000*p.molmass for p in props],
                     k0; slope=ks)
    phase = needphase ? phase_name(q.phase; allow_stable=false) : "liquid"
    return x, mod, phase
end

function frozen_interactions(mod::Model, T)
    return make_model(mod.m, mod.sigma, mod.epsilon, mod.mass_g,
                      mod.k0 + T * mod.kslope)
end

function read_database_pcsaft(q::NamedTuple)
    db, inter = read_source_database(q)
    return (; converged=true, compdatabase=db, compdatabase_interac=inter)
end

function extract_species_prop(q::NamedTuple)
    _, props, _ = lookup_species(q)
    result = [(; name=p.name, x=-99.0, molmass=p.molmass, numseg=p.numseg,
               segdiam=p.segdiam, segenerg=p.segenerg,
               assoflag=-99, assenerg=-99.0, assvol=-99.0) for p in props]
    return (; converged=true, species_prop=result)
end

function protocol_parameters(q::NamedTuple)
    return parameter_records(merge(q, (; parameter_set="protocol")))
end

function titan_study_parameters(q::NamedTuple)
    return parameter_records(merge(q, (; parameter_set="titan2021")))
end

function parameter_records(q::NamedTuple)
    _, props, inter = lookup_species(q)
    return (; converged=true, species_prop=props, interactions=inter)
end

function paper_parameters(q::NamedTuple)
    names = species_names(q)
    lines = data_lines(joinpath(ROOTDIR, "data", "gross2001_parameters.tsv"))
    rows = [split(l, '\t') for l in lines[2:end]]
    props = NamedTuple[]
    for name in names
        k = findfirst(f -> f[1] == name, rows)
        k === nothing && throw(ArgumentError("$name is absent from Gross 2001 Table 2"))
        f = rows[k]
        push!(props, (; name, M=parse(Float64, f[2]), m=parse(Float64, f[3]),
                      sigma=parse(Float64, f[4]), epsilon_k=parse(Float64, f[5]),
                      T_range_K=String(f[6]), AAD_Psat_percent=parse(Float64, f[7]),
                      AAD_v_percent=parse(Float64, f[8]), references=String(f[9])))
    end
    return (; converged=true, species_prop=props)
end

function alkane_correlation(q::NamedTuple)
    M = positive_scalar(q.M_g_mol, "M_g_mol")
    M >= 16.043 || throw(ArgumentError("Appendix B is restricted to n-alkanes and their polymer extrapolation"))
    u = (M - 16.043) / M
    v = (M - 2*16.043) / M
    sigma_i = 3.7039 + u*(-0.3226) + u*v*0.6907
    mi_over_Mi = 0.06233 + u*(-0.02236) + u*v*(-0.01563)
    epsilon_over_k = 150.03 + u*80.68 + u*v*38.96
    return (; converged=true, sigma_i, mi_over_Mi, epsilon_over_k,
             m_i=M*mi_over_Mi)
end

function univ_cst(q::NamedTuple)
    return (; converged=true, a=permutedims(A_COEFF), b=permutedims(B_COEFF))
end