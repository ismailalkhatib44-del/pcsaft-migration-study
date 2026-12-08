const DATA_DIR = normpath(joinpath(@__DIR__, "..", "DATABASE_PCSAFT"))

function read_database_pcsaft(q::NamedTuple)
    dir = String(get(q, :data_dir, DATA_DIR))
    compounds = NamedTuple[]
    for line in eachline(joinpath(dir, "COMPOUNDS_DATA_PC-SAFT_withASSO.data"))
        t = strip(line)
        (isempty(t) || startswith(t, "#")) && continue
        f = split(t; limit=9)
        length(f) >= 8 || throw(ArgumentError("malformed compound database row"))
        push!(compounds, (name=String(f[1]), molmass=parse(Float64, f[2]),
             numseg=parse(Float64, f[3]), segdiam=parse(Float64, f[4]),
             segenerg=parse(Float64, f[5]), assoflag=parse(Int, f[6]),
             assenerg=parse(Float64, f[7]), assvol=parse(Float64, f[8]),
             ref=length(f) == 9 ? String(f[9]) : ""))
    end
    names = [c.name for c in compounds]
    length(unique(names)) == length(names) || throw(ArgumentError("duplicate compound"))
    interactions = NamedTuple[]
    seen = Set{Tuple{String,String}}()
    for line in eachline(joinpath(dir, "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"))
        t = strip(line)
        (isempty(t) || startswith(t, "#")) && continue
        f = split(t; limit=5)
        length(f) >= 4 || throw(ArgumentError("malformed interaction row"))
        n1, n2 = String(f[1]), String(f[2])
        key = n1 < n2 ? (n1, n2) : (n2, n1)
        key in seen && throw(ArgumentError("duplicate or reversed duplicate interaction"))
        push!(seen, key)
        push!(interactions, (name1=n1, name2=n2, a=parse(Float64, f[3]),
                            b=parse(Float64, f[4]), ref=length(f)==5 ? String(f[5]) : ""))
    end
    (converged=true, compdatabase=compounds, compdatabase_interac=interactions)
end

function extract_species_prop(q::NamedTuple)
    db = read_database_pcsaft(q)
    names = strip.(String.(q.species))
    props = NamedTuple[]
    for name in names
        idx = findfirst(c -> c.name == name, db.compdatabase)
        idx === nothing && throw(ArgumentError("species $name is absent from the supplied source database"))
        c = db.compdatabase[idx]
        push!(props, merge(c, (x=-99.0,)))
    end
    (converged=true, species_prop=props)
end

function interaction_parameters(q::NamedTuple)
    db = read_database_pcsaft(q)
    T = positive(q.T_K, "T_K")
    names = strip.(String.(q.species))
    n = length(names)
    K = zeros(n, n)
    for i in 1:n, j in i+1:n
        names[i] == names[j] && throw(ArgumentError("duplicate species in mixture"))
        p = findfirst(c -> (c.name1 == names[i] && c.name2 == names[j]) ||
                          (c.name1 == names[j] && c.name2 == names[i]), db.compdatabase_interac)
        p === nothing && throw(ArgumentError("missing interaction for $(names[i])/$(names[j]); no zero default"))
        row = db.compdatabase_interac[p]
        K[i, j] = K[j, i] = row.a + row.b * 1.0e-4 * T
    end
    (converged=true, k_ij=K)
end

function named_model(q::NamedTuple, T)
    props = extract_species_prop(q).species_prop
    any(c -> c.assoflag != 0, props) &&
        throw(ArgumentError("association is unfinished in the supplied source"))
    K = interaction_parameters(merge(q, (T_K=T,))).k_ij
    make_model(q.x, [c.numseg for c in props], [c.segdiam for c in props],
               [c.segenerg for c in props], [1000*c.molmass for c in props], K)
end

function paper_parameters(q::NamedTuple)
    rows = NamedTuple[]
    requested = strip.(String.(q.species))
    lines = readlines(joinpath(@__DIR__, "..", "data", "gross2001_parameters.csv"))
    for name in requested
        found = false
        for line in lines[2:end]
            f = split(line, ',')
            f[1] == name || continue
            push!(rows, (name=name, molmass=parse(Float64, f[2])/1000,
                numseg=parse(Float64, f[3]), segdiam=parse(Float64, f[4]),
                segenerg=parse(Float64, f[5]), Tmin_K=parse(Float64, f[6]),
                Tmax_K=parse(Float64, f[7])))
            found = true
            break
        end
        found || throw(ArgumentError("unknown exact Table 2 name: $name"))
    end
    (converged=true, species_prop=rows)
end

function alkane_parameters(q::NamedTuple)
    M = positive(q.molar_mass_g_mol, "molar_mass_g_mol")
    M >= 16.043 || throw(ArgumentError("Appendix B correlation is for n-alkanes, M >= 16.043 g/mol"))
    f = (M - 16.043) / M
    g = f * (M - 2*16.043) / M
    sigma = 3.7039 - 0.3226*f + 0.6907*g
    ratio = 0.06233 - 0.02236*f - 0.01563*g
    energy = 150.03 + 80.68*f + 38.96*g
    (converged=true, sigma_i=sigma, m_over_M=ratio, m_i=M*ratio, epsilon_over_k=energy)
end