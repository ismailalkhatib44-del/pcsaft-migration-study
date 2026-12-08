const DEFAULT_DATABASE = normpath(joinpath(@__DIR__,"..","DATABASE_PCSAFT"))
pairkey(a,b) = a <= b ? (a,b) : (b,a)

function read_records(dir)
    compounds = Dict{String,NamedTuple}()
    pairs = Dict{Tuple{String,String},NamedTuple}()
    cf = joinpath(dir,"COMPOUNDS_DATA_PC-SAFT_withASSO.data")
    kf = joinpath(dir,"COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data")
    isfile(cf) && isfile(kf) || throw(ArgumentError("missing PC-SAFT database files in $dir"))
    for line in eachline(cf)
        line = strip(line)
        (isempty(line) || startswith(line,"#")) && continue
        f = split(line;limit=9)
        length(f) >= 8 || throw(ArgumentError("compound row needs eight fields and optional reference"))
        name = String(f[1])
        haskey(compounds,name) && throw(ArgumentError("duplicate compound $name"))
        r = (name=name,molmass=parse(Float64,f[2]),numseg=parse(Float64,f[3]),
             segdiam=parse(Float64,f[4]),segenerg=parse(Float64,f[5]),
             assoflag=parse(Int,f[6]),assenerg=parse(Float64,f[7]),
             assvol=parse(Float64,f[8]),ref=length(f)==9 ? String(f[9]) : "")
        all(v -> isfinite(v) && v > 0,(r.molmass,r.numseg,r.segdiam,r.segenerg)) ||
            throw(ArgumentError("invalid compound parameters"))
        compounds[name] = r
    end
    for line in eachline(kf)
        line = strip(line)
        (isempty(line) || startswith(line,"#")) && continue
        f = split(line;limit=5)
        length(f) >= 4 || throw(ArgumentError("invalid interaction row"))
        a,b = String(f[1]),String(f[2])
        key = pairkey(a,b)
        haskey(pairs,key) && throw(ArgumentError("duplicate or reversed duplicate pair $key"))
        ca,cb = parse(Float64,f[3]),parse(Float64,f[4])
        isfinite(ca) && isfinite(cb) || throw(ArgumentError("nonfinite interaction"))
        pairs[key] = (name1=a,name2=b,a=ca,b=cb,ref=length(f)==5 ? String(f[5]) : "")
    end
    (;compounds,pairs)
end

function database_for(q)
    dataset = get(q,:dataset,"source")
    if dataset == "source"
        return read_records(get(q,:database_dir,DEFAULT_DATABASE))
    elseif dataset == "cordier2021"
        # Explicit supplementary dataset from Cordier 2021 p.4, including the
        # molar mass in the prose and all three specified interaction values.
        db = read_records(DEFAULT_DATABASE)
        db.compounds["C2H6"] = (name="C2H6",molmass=0.0300690,numseg=1.6114,
            segdiam=3.5245,segenerg=190.9926,assoflag=0,assenerg=0.0,
            assvol=0.0,ref="Cordier et al. 2021, p.4 Table 1 and prose")
        for (a,b,k) in (("N2","C2H6",0.07),("CH4","C2H6",0.0))
            db.pairs[pairkey(a,b)] = (name1=a,name2=b,a=k,b=0.0,
                ref="Cordier et al. 2021, p.4")
        end
        return db
    elseif dataset == "protocol"
        db = read_records(DEFAULT_DATABASE)
        for (name,M,m,s,e) in (("propane",0.0440956,2.0020,3.6184,208.110),
                              ("n-hexane",0.0861754,3.0576,3.7983,236.770))
            db.compounds[name] = (name=name,molmass=M,numseg=m,segdiam=s,
                segenerg=e,assoflag=0,assenerg=0.0,assvol=0.0,
                ref="supplied component_parameters.csv")
        end
        for (a,b) in (("CH4","propane"),("propane","n-hexane"))
            db.pairs[pairkey(a,b)] = (name1=a,name2=b,a=0.0,b=0.0,
                ref="supplied protocol: predictive zero-kij convention, not fit")
        end
        return db
    end
    throw(ArgumentError("dataset must be source, cordier2021, or protocol"))
end

function read_database_pcsaft(q::NamedTuple)
    db = database_for(q)
    names = sort!(collect(keys(db.compounds)))
    keys2 = sort!(collect(keys(db.pairs)))
    (;converged=true,compdatabase=[db.compounds[s] for s in names],
      compdatabase_interac=[db.pairs[k] for k in keys2])
end

function extract_species_prop(q::NamedTuple)
    db = database_for(q)
    out = NamedTuple[]
    for s in q.species
        name = strip(String(s))
        haskey(db.compounds,name) || throw(ArgumentError("unknown species $name"))
        push!(out,merge(db.compounds[name],(x=-99.0,)))
    end
    (;converged=true,species_prop=out)
end