function compound_record(name,M,m,sigma,epsilon,flag,energy,volume,ref)
    (name=String(name),molmass=Float64(M),numseg=Float64(m),
     segdiam=Float64(sigma),segenerg=Float64(epsilon),
     assoflag=Int(flag),assenerg=Float64(energy),assvol=Float64(volume),ref=String(ref))
end

function parse_compound(line)
    # Preserve the original fixed-column format; also accept whitespace rows.
    fields = nothing
    if ncodeunits(line) >= 73
        p = [tryparse(Float64,strip(line[a:b])) for (a,b) in
             ((16,32),(33,44),(45,58),(59,73))]
        if all(t -> t !== nothing,p)
            fields = (strip(line[1:15]),Float64.(p),split(strip(line[74:end])))
        end
    end
    if fields === nothing
        t = split(strip(line))
        length(t) >= 5 || throw(ArgumentError("malformed compound row"))
        fields = (String(t[1]),parse.(Float64,t[2:5]),t[6:end])
    end
    name,p,tail = fields
    flag,ae,av = 0,0.0,0.0
    refstart = 1
    if length(tail) >= 3 && tryparse(Int,tail[1]) !== nothing &&
       tryparse(Float64,tail[2]) !== nothing && tryparse(Float64,tail[3]) !== nothing
        flag = parse(Int,tail[1])
        ae,av = parse(Float64,tail[2]),parse(Float64,tail[3])
        refstart = 4
    end
    compound_record(name,p[1],p[2],p[3],p[4],flag,ae,av,join(tail[refstart:end]," "))
end

function parse_interaction(line)
    if ncodeunits(line) >= 54
        a,b = tryparse(Float64,strip(line[31:42])),tryparse(Float64,strip(line[43:54]))
        if a !== nothing && b !== nothing
            return (name1=strip(line[1:15]),name2=strip(line[16:30]),
                    a=a,b=b,ref=strip(line[55:end]))
        end
    end
    t = split(strip(line))
    length(t) >= 4 || throw(ArgumentError("malformed interaction row"))
    (name1=String(t[1]),name2=String(t[2]),a=parse(Float64,t[3]),
     b=parse(Float64,t[4]),ref=join(t[5:end]," "))
end

function load_database(dir)
    compoundfile = joinpath(dir,"COMPOUNDS_DATA_PC-SAFT_withASSO.data")
    interfile = joinpath(dir,"COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data")
    isfile(compoundfile) && isfile(interfile) ||
        throw(ArgumentError("both source database files must exist in $dir"))
    compounds = NamedTuple[]
    interactions = NamedTuple[]
    for line in eachline(compoundfile)
        t = strip(line)
        (isempty(t) || startswith(t,"#")) && continue
        push!(compounds,parse_compound(line))
    end
    for line in eachline(interfile)
        t = strip(line)
        (isempty(t) || startswith(t,"#")) && continue
        push!(interactions,parse_interaction(line))
    end
    names = [r.name for r in compounds]
    length(unique(names)) == length(names) ||
        throw(ArgumentError("duplicate compound in database"))
    seen = Set{Tuple{String,String}}()
    for row in interactions
        pair = row.name1 <= row.name2 ? (row.name1,row.name2) : (row.name2,row.name1)
        pair in seen && throw(ArgumentError("duplicate symmetric interaction pair $pair"))
        push!(seen,pair)
        isfinite(row.a) && isfinite(row.b) ||
            throw(ArgumentError("nonfinite interaction coefficient"))
    end
    for row in compounds
        for v in (row.molmass,row.numseg,row.segdiam,row.segenerg)
            positive(v,"database parameter")
        end
    end
    (compdatabase=compounds,compdatabase_interac=interactions,converged=true)
end

function read_database_pcsaft(q::NamedTuple)
    dataset = String(getq(q,:dataset,"source"))
    if dataset == "source"
        return load_database(String(getq(q,:data_dir,DATA_DIR)))
    elseif dataset == "cordier2021"
        # Explicit opt-in to the ternary study, rather than implicit augmentation.
        source = load_database(DATA_DIR)
        comps = copy(source.compdatabase)
        push!(comps,compound_record("C2H6",0.0300690,1.6114,3.5245,190.9926,
                                   0,0,0,"Cordier et al. 2021 Table 1"))
        inter = copy(source.compdatabase_interac)
        push!(inter,(name1="C2H6",name2="N2",a=0.07,b=0.0,
                     ref="Cordier et al. 2021 p.4"))
        push!(inter,(name1="C2H6",name2="CH4",a=0.0,b=0.0,
                     ref="Cordier et al. 2021 p.4"))
        return (compdatabase=comps,compdatabase_interac=inter,converged=true)
    end
    throw(ArgumentError("dataset must be source or cordier2021"))
end

function find_species(q)
    names = strip.(String.(collect(q.species)))
    # Species names retain their source case.
    isempty(names) && throw(ArgumentError("species vector cannot be empty"))
    length(unique(names)) == length(names) ||
        throw(ArgumentError("duplicate species names"))
    db = read_database_pcsaft(q)
    props = NamedTuple[]
    for name in names
        i = findfirst(r -> r.name == name,db.compdatabase)
        i === nothing && throw(ArgumentError("species $name is absent from the selected database"))
        push!(props,db.compdatabase[i])
    end
    names,props,db
end

function named_inputs(q)
    names,props,db = find_species(q)
    x = composition(q.x,length(names))
    all(r -> r.assoflag == 0,props) ||
        throw(ArgumentError("association is unfinished in the source and unsupported"))
    n = length(names)
    ka,kb = zeros(n,n),zeros(n,n)
    for i in 1:n, j in i+1:n
        k = findfirst(r -> (r.name1 == names[i] && r.name2 == names[j]) ||
                          (r.name2 == names[i] && r.name1 == names[j]),
                      db.compdatabase_interac)
        k === nothing && throw(ArgumentError("missing source interaction for $(names[i])/$(names[j])"))
        row = db.compdatabase_interac[k]
        ka[i,j] = ka[j,i] = row.a
        kb[i,j] = kb[j,i] = row.b
    end
    model = _model([r.numseg for r in props],[r.segdiam for r in props],
                   [r.segenerg for r in props],1000 .* [r.molmass for r in props],
                   ka; kb=kb)
    names,x,model
end

function extract_species_prop(q::NamedTuple)
    names,props,_ = find_species(q)
    # Source extraction used -99 sentinel values for quantities it did not supply.
    out = [(name=names[i],x=-99.0,molmass=p.molmass,numseg=p.numseg,
            segdiam=p.segdiam,segenerg=p.segenerg,assoflag=-99,
            assenerg=-99.0,assvol=-99.0) for (i,p) in enumerate(props)]
    (species_prop=out,converged=true)
end

function source_outputs(s)
    merge(s,(rho=s.rho_kg_m3,ares=s.Ares_J_mol,a_res=s.Ares_J_mol,
             ln_phi_k=s.lnphi, P=s.P_Pa, Psaft=s.P_Pa))
end

function pcsaft_PT(q::NamedTuple)
    _,x,model = named_inputs(q)
    T = positive(q.T_K,"T_K")
    P = positive(q.P_Pa,"P_Pa")
    ph = phasecheck(q.phase; stable=false)
    source_outputs(select_state(T,P,x,model,ph))
end

Zandmu_pcsaft_PT(q::NamedTuple) = pcsaft_PT(q)

function pcsaft_rhoT(q::NamedTuple)
    _,x,model = named_inputs(q)
    phasecheck(q.phase; stable=false)
    T = positive(q.T_K,"T_K")
    massrho = positive(q.rho_kg_m3,"rho_kg_m3")
    molrho = massrho/sum(x.*model.mass)
    source_outputs(properties(T,molrho,x,model))
end

P_pcsaft_rho(q::NamedTuple) = pcsaft_rhoT(q)

function P_pcsaft_eta(q::NamedTuple)
    _,x,model = named_inputs(q)
    T = positive(q.T_K,"T_K")
    eta = positive(q.eta,"eta")
    eta < ETAMAX || throw(DomainError(eta,"packing exceeds closest packing"))
    source_outputs(properties(T,eta*eta_scale(T,x,model),x,model))
end

function pcsaft_Prho(q::NamedTuple)
    _,x,model = named_inputs(q)
    phasecheck(q.phase; stable=false)
    P = positive(q.P_Pa,"P_Pa")
    massrho = positive(q.rho_kg_m3,"rho_kg_m3")
    rho = massrho/sum(x.*model.mass)
    T,ok,it = inverse_temperature(P,rho,x,model; guess=getq(q,:T_guess_K,273.0))
    if !ok
        return merge(source_outputs(failed_state(length(x),"temperature inversion failed")),
                     (T=NaN,iterations=it))
    end
    merge(source_outputs(properties(T,rho,x,model)),(T=T,iterations=it))
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    _,x,model = named_inputs(q)
    T = positive(q.T_K,"T_K")
    P = positive(q.P_Pa,"P_Pa")
    ph = phasecheck(q.phase; stable=false)
    s = select_state(T,P,x,model,ph)
    a = select_state(T*(1-1e-4),P,x,model,ph)
    b = select_state(T*(1+1e-4),P,x,model,ph)
    ok = s.converged && a.converged && b.converged
    alpha = ok ? -(b.rho_kg_m3-a.rho_kg_m3)/(2e-4*T*s.rho_kg_m3) : NaN
    (alpha_V=alpha,converged=ok,message=ok ? "ok" : "density solve failed")
end

function cpcv_ssound(q::NamedTuple)
    names,x,model = named_inputs(q)
    T = positive(q.T_K,"T_K")
    P = positive(q.P_Pa,"P_Pa")
    ph = phasecheck(q.phase; stable=false)
    cp0 = sum(x[i]*cp0_value(names[i],T) for i in eachindex(x))
    heat_capacity_raw(T,P,x,model,ph,cp0; source_mass=true)
end

function legacy_enthalpy(q::NamedTuple)
    _,x,model = named_inputs(q)
    T = positive(q.T_K,"T_K")
    P = positive(q.P_Pa,"P_Pa")
    ph = phasecheck(q.phase; stable=false)
    frozen = frozen_model(model,T)
    s = select_state(T,P,x,frozen,ph)
    a = select_state(T*(1-1e-4),P,x,frozen,ph)
    b = select_state(T*(1+1e-4),P,x,frozen,ph)
    ok = s.converged && a.converged && b.converged
    h = ok ? -(b.Ares_J_mol-a.Ares_J_mol)/(2e-4*T*R)+s.Z-1 : NaN
    (hressRT=h,converged=ok,
     message=ok ? "legacy fixed-P, dimensional-A derivative; not thermodynamic Hres/RT" :
                  "density solve failed")
end

function pcsaft_demo(q::NamedTuple)
    base = merge(q,(species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=1.5e5))
    vapor = pcsaft_PT(merge(base,(phase="vapor",)))
    liquid = pcsaft_PT(merge(base,(phase="liquid",)))
    ternary = if getq(q,:dataset,"source") == "cordier2021"
        tq = merge(q,(species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],
                      T_K=90.0,P_Pa=1.5e5,phase="liquid"))
        s = pcsaft_PT(tq)
        inv = s.converged ? pcsaft_Prho(merge(tq,(rho_kg_m3=s.rho,))) :
                           (converged=false,T=NaN,message="density solve failed")
        (state=s,inverse=inv,converged=s.converged && inv.converged)
    else
        (converged=false,message="source slice lacks C2H6 and its interactions; opt in to dataset=cordier2021")
    end
    (vapor=vapor,liquid=liquid,ternary=ternary,
     converged=vapor.converged && liquid.converged && ternary.converged)
end