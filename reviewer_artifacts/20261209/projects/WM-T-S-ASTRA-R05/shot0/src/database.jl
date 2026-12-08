function read_database_pcsaft(q::NamedTuple)
    directory = get(q, :data_dir, DATABASE_DIR)
    compound_file = joinpath(directory, "COMPOUNDS_DATA_PC-SAFT_withASSO.data")
    interaction_file = joinpath(directory, "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data")
    compounds = NamedTuple[]
    interactions = NamedTuple[]
    names = Set{String}()
    pairs = Set{Tuple{String,String}}()
    for line in eachline(compound_file)
        text = strip(line)
        (isempty(text) || startswith(text, "#")) && continue
        v = split(text)
        length(v) >= 5 || throw(ArgumentError("incomplete compound row"))
        name = String(v[1])
        name in names && throw(ArgumentError("duplicate compound $name"))
        push!(names, name)
        mass, m, sigma, epsilon = parse.(Float64, v[2:5])
        for (value, label) in ((mass, "molmass"), (m, "numseg"),
                                (sigma, "segdiam"), (epsilon, "segenerg"))
            positive(value, label)
        end
        association = length(v) >= 8 ? tryparse(Int, v[6]) : nothing
        flag = association === nothing ? 0 : association
        energy = association === nothing ? 0.0 : parse(Float64, v[7])
        volume = association === nothing ? 0.0 : parse(Float64, v[8])
        startref = association === nothing ? 6 : 9
        reference = length(v) >= startref ? join(v[startref:end], " ") : ""
        push!(compounds, (name=name, molmass=mass, numseg=m, segdiam=sigma,
                          segenerg=epsilon, assoflag=flag, assenerg=energy,
                          assvol=volume, ref=reference))
    end
    for line in eachline(interaction_file)
        text = strip(line)
        (isempty(text) || startswith(text, "#")) && continue
        v = split(text)
        length(v) >= 4 || throw(ArgumentError("incomplete interaction row"))
        name1, name2 = String(v[1]), String(v[2])
        name1 != name2 || throw(ArgumentError("self-interaction row is not allowed"))
        name1 in names && name2 in names ||
            throw(ArgumentError("interaction references a missing compound"))
        key = name1 < name2 ? (name1, name2) : (name2, name1)
        key in pairs && throw(ArgumentError("duplicate unordered interaction pair $key"))
        push!(pairs, key)
        a, b = parse.(Float64, v[3:4])
        all(isfinite, (a, b)) || throw(ArgumentError("nonfinite interaction coefficients"))
        push!(interactions, (name1=name1, name2=name2, a=a, b=b,
                             ref=length(v) > 4 ? join(v[5:end], " ") : ""))
    end
    isempty(compounds) && throw(ArgumentError("empty compound database"))
    return (compdatabase=compounds, compdatabase_interac=interactions, converged=true)
end

function selected_compounds(q)
    database = read_database_pcsaft(q)
    names = strip.(String.(collect(q.species)))
    isempty(names) && throw(ArgumentError("species must not be empty"))
    length(unique(names)) == length(names) ||
        throw(ArgumentError("duplicate species names; combine their mole fractions"))
    props = NamedTuple[]
    for name in names
        index = findfirst(p -> p.name == name, database.compdatabase)
        index === nothing && throw(ArgumentError("species $name is not in the supplied source database"))
        push!(props, database.compdatabase[index])
    end
    return names, props, database
end

function extract_species_prop(q::NamedTuple)
    names, props, database = selected_compounds(q)
    return (species_prop=[merge(p, (x=-99.0,)) for p in props], converged=true)
end

function named_parameters(q, T)
    names, props, database = selected_compounds(q)
    any(p.assoflag != 0 for p in props) &&
        throw(ArgumentError("association is unfinished in the source and unsupported here"))
    n = length(names)
    kij = zeros(n, n)
    for i in 1:n, j in i+1:n
        index = findfirst(p -> (p.name1 == names[i] && p.name2 == names[j]) ||
                              (p.name2 == names[i] && p.name1 == names[j]),
                          database.compdatabase_interac)
        index === nothing &&
            throw(ArgumentError("missing interaction pair $(names[i]), $(names[j]); no zero-kij fallback"))
        row = database.compdatabase_interac[index]
        kij[i, j] = kij[j, i] = row.a + row.b * 1e-4 * T
    end
    x, model = parameters(q.x, [p.numseg for p in props], [p.segdiam for p in props],
                          [p.segenerg for p in props], kij;
                          mass=[p.molmass * 1000 for p in props])
    return x, model
end

function univ_cst(q::NamedTuple)
    return (a=permutedims(A), b=permutedims(B), converged=true)
end