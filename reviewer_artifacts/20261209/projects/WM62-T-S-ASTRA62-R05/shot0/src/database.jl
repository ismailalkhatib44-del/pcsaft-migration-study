const DB_DIR = normpath(joinpath(@__DIR__,"..","DATABASE_PCSAFT"))
const datafilename = joinpath(DB_DIR,"COMPOUNDS_DATA_PC-SAFT_withASSO.data")
const datafilename_inter = joinpath(DB_DIR,"COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data")

function dbnumber(s)
    a = tryparse(Float64,replace(String(s),'D'=>'E','d'=>'e'))
    a !== nothing && isfinite(a) || throw(ArgumentError("invalid database number $s"))
    return a
end

function row_fields(line,names)
    # Names occupy A15 fields in both original files. Whitespace-separated
    # records are accepted as well, including compact user-supplied files.
    if length(line) >= 15*names && isascii(first(line,15*names))
        head = [strip(line[15*(i-1)+1:15*i]) for i in 1:names]
        rest = split(strip(line[15*names+1:end]))
        if all(s -> !isempty(s),head) && !isempty(rest) &&
           tryparse(Float64,replace(String(rest[1]),'D'=>'E','d'=>'e')) !== nothing &&
           all(s -> !occursin(r"\s+[+-]?\d+\.\d+",s),head)
            return vcat(String.(head),String.(rest))
        end
    end
    return String.(split(strip(line)))
end

function compound_row(line)
    f = row_fields(line,1)
    length(f) >= 5 || throw(ArgumentError("incomplete compound record"))
    name = f[1]
    values = dbnumber.(f[2:5])
    all(t -> t > 0,values) || throw(ArgumentError("nonpositive parameter for $name"))
    flag,ae,av = 0,0.0,0.0
    refstart = 6
    if length(f) >= 8 && tryparse(Int,f[6]) !== nothing &&
       tryparse(Float64,f[7]) !== nothing && tryparse(Float64,f[8]) !== nothing
        flag = parse(Int,f[6])
        ae,av = dbnumber(f[7]),dbnumber(f[8])
        refstart = 9
    end
    ref = refstart <= length(f) ? join(f[refstart:end]," ") : ""
    return (name=name,molmass=values[1],numseg=values[2],segdiam=values[3],
            segenerg=values[4],assoflag=flag,assenerg=ae,assvol=av,ref=ref)
end

function interaction_row(line)
    f = row_fields(line,2)
    length(f) >= 4 || throw(ArgumentError("incomplete interaction record"))
    return (name1=f[1],name2=f[2],a=dbnumber(f[3]),b=dbnumber(f[4]),
            ref=length(f)>4 ? join(f[5:end]," ") : "")
end

function records(filename,reader)
    isfile(filename) || throw(ArgumentError("database file does not exist: $filename"))
    rows = NamedTuple[]
    for (i,line) in enumerate(eachline(filename))
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        try
            push!(rows,reader(line))
        catch e
            e isa ArgumentError || rethrow()
            throw(ArgumentError("$filename line $i: $(e.msg)"))
        end
    end
    return rows
end

pairkey(a,b) = a <= b ? (a,b) : (b,a)

function read_database_pcsaft(q::NamedTuple)
    file1 = get(q,:compound_file,datafilename)
    file2 = get(q,:interaction_file,datafilename_inter)
    comps = records(file1,compound_row)
    pairs = records(file2,interaction_row)
    if get(q,:include_ethane,false)
        push!(comps,(name="C2H6",molmass=0.0300690,numseg=1.6114,
                     segdiam=3.5245,segenerg=190.9926,assoflag=0,
                     assenerg=0.0,assvol=0.0,ref="Cordier et al. (2021), Table 1 and page 4"))
        push!(pairs,(name1="C2H6",name2="N2",a=0.07,b=0.0,
                     ref="Cordier et al. (2021), page 4"))
        push!(pairs,(name1="C2H6",name2="CH4",a=0.0,b=0.0,
                     ref="Cordier et al. (2021), page 4"))
    end
    isempty(comps) && throw(ArgumentError("empty compound database"))
    names = Set{String}()
    for row in comps
        row.name in names && throw(ArgumentError("duplicate compound $(row.name)"))
        push!(names,row.name)
    end
    keys = Set{Tuple{String,String}}()
    for row in pairs
        key = pairkey(row.name1,row.name2)
        key in keys && throw(ArgumentError("duplicate interaction $key"))
        row.name1 == row.name2 && throw(ArgumentError("self interaction record"))
        push!(keys,key)
    end
    return (converged=true,compdatabase=comps,compdatabase_interac=pairs)
end

function names_of(q)
    v = q.species
    (v isa AbstractVector || v isa Tuple) && !isempty(v) ||
        throw(ArgumentError("species must be a nonempty vector of names"))
    all(t -> t isa AbstractString && !isempty(strip(t)),v) ||
        throw(ArgumentError("invalid compound name"))
    names = String[strip(s) for s in v]
    length(unique(names)) == length(names) || throw(ArgumentError("duplicate species in mixture"))
    return names
end

function single_name(q)
    names = names_of(q)
    length(names) == 1 || throw(ArgumentError("this correlation is for a single species"))
    return names[1]
end

function database_for(q)
    if haskey(q,:database)
        return q.database
    end
    return read_database_pcsaft(q)
end

function lookup(db,names)
    return map(names) do name
        i = findfirst(r -> r.name == name,db.compdatabase)
        i === nothing && throw(ArgumentError("compound $name absent from parameter database"))
        db.compdatabase[i]
    end
end

function extract_species_prop(q::NamedTuple)
    names = names_of(q)
    rows = lookup(database_for(q),names)
    props = [(name=r.name,x=-99.0,molmass=r.molmass,numseg=r.numseg,
              segdiam=r.segdiam,segenerg=r.segenerg,assoflag=-99,
              assenerg=-99.0,assvol=-99.0) for r in rows]
    return (converged=true,species_prop=props,
            molmass=[r.molmass for r in rows],numseg=[r.numseg for r in rows],
            segdiam=[r.segdiam for r in rows],segenerg=[r.segenerg for r in rows])
end

function interaction_matrix(db,names,T)
    n = length(names)
    K = zeros(n,n)
    for i in 1:n, j in i+1:n
        key = pairkey(names[i],names[j])
        ix = findfirst(r -> pairkey(r.name1,r.name2) == key,db.compdatabase_interac)
        ix === nothing && throw(ArgumentError("missing interaction for $key"))
        r = db.compdatabase_interac[ix]
        K[i,j] = K[j,i] = r.a+r.b*1e-4*T
    end
    return K
end

function interaction_parameters(q::NamedTuple)
    names = names_of(q)
    db = database_for(q)
    lookup(db,names)
    return (converged=true,k_ij=interaction_matrix(db,names,positive(q.T_K,"T_K")))
end

function named_inputs(q)
    names = names_of(q)
    x = fractions(q.x,length(names))
    db = database_for(q)
    rows = lookup(db,names)
    all(r -> r.assoflag == 0,rows) ||
        throw(ArgumentError("association terms are unfinished in the supplied source"))
    return (names=names,x=x,db=db,rows=rows,
            mass=sum(x[i]*rows[i].molmass for i in eachindex(x)))
end

function named_parameters(s,T)
    K = interaction_matrix(s.db,s.names,T)
    return parameters([r.numseg for r in s.rows],[r.segdiam for r in s.rows],
                      [r.segenerg for r in s.rows],[1000*r.molmass for r in s.rows],K)
end

function named_context(s,T)
    return prepare(T,s.x,named_parameters(s,T),TITAN)
end

function native_fixed(c,rho)
    e = check_packing(rho/molarmass(c)*c.h)
    ar,Z,mu = chemical(c,e)
    A = ar*R_gas*c.T
    P = pressure_at(c,e)
    isfinite(P) && isfinite(A) || throw(NoSolution("nonfinite fixed-density result"))
    return (converged=true,Psaft=P,P=P,Z=Z,muskT_k=mu,ares=A,a_res=A,
            rho=rho,rho_MKSA=rho,eta=e,T=c.T,rho_mol_m3=e/c.h,
            mechanically_stable=pressure_slope(c,e)>0)
end

function P_pcsaft_rho(q::NamedTuple)
    s = named_inputs(q)
    T = positive(q.T_K,"T_K")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")
    return guarded() do
        native_fixed(named_context(s,T),rho)
    end
end

function P_pcsaft_eta(q::NamedTuple)
    s = named_inputs(q)
    T = positive(q.T_K,"T_K")
    c = named_context(s,T)
    e = haskey(q,:eta) ? check_packing(positive(q.eta,"eta")) :
        check_packing(positive(q.rho_kg_m3,"rho_kg_m3")*c.h/s.mass)
    return guarded() do
        native_fixed(c,e/c.h*s.mass)
    end
end

function pcsaft_rhoT(q::NamedTuple)
    phase_name(q.phase)
    r = P_pcsaft_rho(q)
    r.converged || return r
    if r.Z <= 0
        return merge(r,(converged=false,reason="nonpositive Z precludes real log fugacity",
                        ln_phi_k=fill(NaN,length(r.muskT_k))))
    end
    return merge(r,(ln_phi_k=r.muskT_k .- log(r.Z),))
end

function native_PT_result(c,P,ph)
    r = state_at(c,P,ph)
    return (converged=true,rho=r.rho_kg_m3,rho_MKSA=r.rho_kg_m3,
            muskT_k=r.muskT_k,ln_phi_k=r.lnphi,Z=r.Z,eta=r.eta,
            ares=r.Ares_J_mol,a_res=r.Ares_J_mol,P=P,T=c.T,
            rho_mol_m3=r.rho_mol_m3,Hres_J_mol=r.Hres_J_mol,
            hressRT_fixed_density=r.Hres_J_mol/(R_gas*c.T),
            pressure_residual_Pa=r.pressure_residual_Pa)
end

function Zandmu_pcsaft_PT(q::NamedTuple)
    s = named_inputs(q)
    P = positive(q.P_Pa,"P_Pa")
    T = positive(q.T_K,"T_K")
    ph = phase_name(q.phase)
    return guarded() do
        native_PT_result(named_context(s,T),P,ph)
    end
end

function pcsaft_PT(q::NamedTuple)
    s = named_inputs(q)
    P = positive(q.P_Pa,"P_Pa")
    T = positive(q.T_K,"T_K")
    ph = phase_name(q.phase)
    return guarded() do
        c = named_context(s,T)
        r = native_PT_result(c,P,ph)
        # Reproduce the optional legacy hressRT, including frozen kij
        # and the isobaric difference of dimensional Helmholtz energy.
        T1,T2 = T*(1-1e-4),T*(1+1e-4)
        c1 = prepare(T1,s.x,c.p,TITAN)
        c2 = prepare(T2,s.x,c.p,TITAN)
        e1 = density_root(c1,P,ph)
        e2 = density_root(c2,P,ph)
        A1 = R_gas*T1*reduced(c1,e1)
        A2 = R_gas*T2*reduced(c2,e2)
        h = -(A2-A1)/(T2-T1)/R_gas+r.Z-1
        isfinite(h) || throw(NoSolution("nonfinite legacy enthalpy difference"))
        merge(r,(hressRT=h,))
    end
end

# Bracket the temperature root connected to the original 273 K start.
# Every temperature trial rebuilds temperature-dependent interactions.
function temperature_root(s,P,rho)
    function residual(T)
        c = named_context(s,T)
        e = rho*c.h/s.mass
        if !(0 < e <= ETA_MAX)
            return nothing
        end
        f = pressure_at(c,e)-P
        return isfinite(f) ? f : nothing
    end
    T0 = 273.0
    f0 = residual(T0)
    for i in 1:70
        f0 !== nothing && break
        T0 *= 1.3
        f0 = residual(T0)
    end
    f0 === nothing && throw(NoSolution("no admissible temperature at this density"))
    tol = max(2e-10*P,2e-6)
    abs(f0) <= tol && return T0
    lower = f0 > 0
    a,fa = T0,f0
    b,fb = T0,f0
    found = false
    for k in 1:180
        t = lower ? a*0.9 : b*1.2
        f = residual(t)
        if f === nothing
            if lower
                bad,good = t,a
                for j in 1:60
                    mid = (bad+good)/2
                    if residual(mid) === nothing
                        bad = mid
                    else
                        good = mid
                    end
                end
                t = good
                f = residual(t)
            end
            f === nothing && break
        end
        abs(f) <= tol && return t
        if lower
            b,fb = a,fa
            a,fa = t,f
        else
            a,fa = b,fb
            b,fb = t,f
        end
        if signbit(fa) != signbit(fb)
            found = true
            break
        end
        b > a || break
    end
    found || throw(NoSolution("temperature root could not be bracketed"))
    for k in 1:120
        m = (a+b)/2
        f = residual(m)
        f === nothing && throw(NoSolution("temperature left the EOS domain"))
        abs(f) <= tol && return m
        if signbit(f) == signbit(fa)
            a,fa = m,f
        else
            b,fb = m,f
        end
        if b-a <= 5*eps(m)
            t = abs(fa) < abs(fb) ? a : b
            abs(residual(t)) <= max(2e-8*P,2e-5) && return t
            break
        end
    end
    throw(NoSolution("temperature iteration did not converge"))
end

function Zandmu_pcsaft_Prho(q::NamedTuple)
    s = named_inputs(q)
    phase_name(q.phase)
    P = positive(q.P_Pa,"P_Pa")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")
    return guarded() do
        T = temperature_root(s,P,rho)
        r = native_fixed(named_context(s,T),rho)
        r.Z > 0 || throw(NoSolution("nonpositive Z at temperature root"))
        merge(r,(T=T,T_K=T,ln_phi_k=r.muskT_k .- log(r.Z),
                 pressure_residual_Pa=r.Psaft-P))
    end
end

pcsaft_Prho(q::NamedTuple) = Zandmu_pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    s = named_inputs(q)
    ph = phase_name(q.phase)
    P = positive(q.P_Pa,"P_Pa")
    T = positive(q.T_K,"T_K")
    return guarded() do
        function density(t)
            c = named_context(s,t)
            return density_root(c,P,ph)/c.h*s.mass
        end
        t1,t2 = T*(1-1e-4),T*(1+1e-4)
        rho = density(T)
        alpha = -(density(t2)-density(t1))/(t2-t1)/rho
        isfinite(alpha) || throw(NoSolution("nonfinite expansion coefficient"))
        (converged=true,alpha_V=alpha,rho=rho)
    end
end