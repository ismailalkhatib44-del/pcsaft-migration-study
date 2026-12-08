const DEFAULT_DATABASE_DIR = normpath(joinpath(@__DIR__, "..", "DATABASE_PCSAFT"))

function load_database(directory)
    compounds = NamedTuple[]
    interactions = NamedTuple[]
    names = Set{String}()
    pairs = Set{Tuple{String,String}}()
    compound_file = joinpath(directory, "COMPOUNDS_DATA_PC-SAFT_withASSO.data")
    interaction_file = joinpath(directory, "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data")
    for line in eachline(compound_file)
        row = strip(line)
        (isempty(row) || startswith(row, "#")) && continue
        f = split(row)
        length(f) >= 5 || throw(ArgumentError("invalid compound database row"))
        name = String(f[1])
        name in names && throw(ArgumentError("duplicate compound $name"))
        push!(names, name)
        vals = parse.(Float64, f[2:5])
        all(v -> isfinite(v) && v > 0, vals) ||
            throw(ArgumentError("invalid compound parameters"))
        hasassoc = length(f) >= 8 && tryparse(Int, f[6]) !== nothing &&
                   tryparse(Float64, f[7]) !== nothing &&
                   tryparse(Float64, f[8]) !== nothing
        flag = hasassoc ? parse(Int, f[6]) : 0
        energy = hasassoc ? parse(Float64, f[7]) : 0.0
        volume = hasassoc ? parse(Float64, f[8]) : 0.0
        start = hasassoc ? 9 : 6
        ref = length(f) >= start ? join(f[start:end], " ") : ""
        push!(compounds, (name=name, molmass=vals[1], numseg=vals[2],
                         segdiam=vals[3], segenerg=vals[4],
                         assoflag=flag, assenerg=energy, assvol=volume, ref=ref))
    end
    for line in eachline(interaction_file)
        row = strip(line)
        (isempty(row) || startswith(row, "#")) && continue
        f = split(row)
        length(f) >= 4 || throw(ArgumentError("invalid interaction database row"))
        name1, name2 = String(f[1]), String(f[2])
        pair = name1 <= name2 ? (name1,name2) : (name2,name1)
        pair in pairs && throw(ArgumentError("duplicate or reversed interaction row $pair"))
        push!(pairs, pair)
        a, b = parse(Float64,f[3]), parse(Float64,f[4])
        isfinite(a) && isfinite(b) || throw(ArgumentError("invalid interaction coefficients"))
        push!(interactions, (name1=name1, name2=name2, a=a, b=b,
                             ref=length(f)>4 ? join(f[5:end]," ") : ""))
    end
    isempty(compounds) && throw(ArgumentError("empty compound database"))
    (compdatabase=compounds, compdatabase_interac=interactions)
end

# Data are loaded relative to the project, never the caller's working directory.
const DEFAULT_DATABASE = load_database(DEFAULT_DATABASE_DIR)

function database_for(q)
    haskey(q, :database_dir) ? load_database(String(q.database_dir)) : DEFAULT_DATABASE
end

function read_database_pcsaft(q::NamedTuple)
    db = database_for(q)
    (converged=true, compdatabase=copy(db.compdatabase),
     compdatabase_interac=copy(db.compdatabase_interac))
end

function lookup_species(names, db)
    names isa AbstractVector || throw(ArgumentError("species must be a vector of source names"))
    isempty(names) && throw(ArgumentError("species cannot be empty"))
    clean = strip.(String.(names))
    length(unique(clean)) == length(clean) ||
        throw(ArgumentError("duplicate species; combine their mole fractions"))
    rows = NamedTuple[]
    for name in clean
        index = findfirst(r -> r.name == name, db.compdatabase)
        index === nothing && throw(ArgumentError("species $name is absent from the selected database"))
        push!(rows, db.compdatabase[index])
    end
    rows
end

function extract_species_prop(q::NamedTuple)
    rows = lookup_species(q.species, database_for(q))
    props = [(name=r.name, x=-99.0, molmass=r.molmass, numseg=r.numseg,
              segdiam=r.segdiam, segenerg=r.segenerg,
              assoflag=-99, assenerg=-99.0, assvol=-99.0, ref=r.ref) for r in rows]
    (converged=true, species_prop=props)
end

function source_context(q)
    db = database_for(q)
    rows = lookup_species(q.species, db)
    x = composition(q.x, length(rows))
    any(r -> r.assoflag != 0, rows) &&
        throw(ArgumentError("association is unfinished in the source and is unsupported"))
    coeff_a = zeros(length(rows), length(rows))
    coeff_b = similar(coeff_a)
    fill!(coeff_b, 0.0)
    for i in eachindex(rows), j in i+1:length(rows)
        index = findfirst(db.compdatabase_interac) do r
            (r.name1 == rows[i].name && r.name2 == rows[j].name) ||
            (r.name2 == rows[i].name && r.name1 == rows[j].name)
        end
        index === nothing && throw(ArgumentError(
            "missing interaction parameters for $(rows[i].name) and $(rows[j].name)"))
        pair = db.compdatabase_interac[index]
        coeff_a[i,j] = coeff_a[j,i] = pair.a
        coeff_b[i,j] = coeff_b[j,i] = pair.b
    end
    (rows=rows, x=x, a=coeff_a, b=coeff_b)
end

function source_model(context, T)
    r = context.rows
    Model(copy(context.x), [v.numseg for v in r], [v.segdiam for v in r],
          [v.segenerg for v in r], [1000v.molmass for v in r],
          context.a + context.b * (1e-4*T))
end

function univ_cst(q::NamedTuple)
    (converged=true, a=permutedims(A), b=permutedims(B))
end