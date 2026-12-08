const ROOT = normpath(joinpath(@__DIR__,".."))

function read_compounds(path)
    out = NamedTuple[]
    seen = Set{String}()
    for line in eachline(path)
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        f = split(s)
        length(f) >= 5 || throw(ArgumentError("malformed compound record"))
        name = String(f[1])
        name in seen && throw(ArgumentError("duplicate compound $name"))
        push!(seen,name)
        M,m,d,e = parse.(Float64,f[2:5])
        all(t -> isfinite(t) && t>0,(M,m,d,e)) ||
            throw(ArgumentError("nonpositive compound parameter"))
        flag,ae,av,start = 0,0.0,0.0,6
        if length(f) >= 8 && tryparse(Int,f[6]) !== nothing
            flag = parse(Int,f[6])
            ae,av = parse.(Float64,f[7:8])
            start = 9
        end
        ref = start <= length(f) ? join(f[start:end]," ") : ""
        push!(out,(name=name,molmass=M,numseg=m,segdiam=d,segenerg=e,
                   assoflag=flag,assenerg=ae,assvol=av,ref=ref))
    end
    isempty(out) && throw(ArgumentError("empty compound database"))
    return out
end

function read_interactions(path)
    out = NamedTuple[]
    seen = Set{Tuple{String,String}}()
    for line in eachline(path)
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        f = split(s)
        length(f) >= 4 || throw(ArgumentError("malformed interaction record"))
        n1,n2 = String(f[1]),String(f[2])
        key = n1 <= n2 ? (n1,n2) : (n2,n1)
        key in seen && throw(ArgumentError("duplicate interaction $key"))
        push!(seen,key)
        a,b = parse.(Float64,f[3:4])
        isfinite(a) && isfinite(b) || throw(ArgumentError("nonfinite interaction"))
        n1 != n2 || throw(ArgumentError("self interaction records are unnecessary"))
        ref = length(f)>4 ? join(f[5:end]," ") : ""
        push!(out,(name1=n1,name2=n2,a=a,b=b,ref=ref))
    end
    return out
end

function database_paths(q)
    db = String(get(q,:database,"source"))
    if db == "source"
        cp = joinpath(ROOT,"DATABASE_PCSAFT","COMPOUNDS_DATA_PC-SAFT_withASSO.data")
        ip = joinpath(ROOT,"DATABASE_PCSAFT","COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data")
    elseif db == "cordier2021"
        cp = joinpath(ROOT,"data","cordier2021_compounds.data")
        ip = joinpath(ROOT,"data","cordier2021_interactions.data")
    elseif db == "protocol"
        cp = joinpath(ROOT,"data","protocol_compounds.data")
        ip = joinpath(ROOT,"data","protocol_interactions.data")
    else
        throw(ArgumentError("database must be source, cordier2021, or protocol"))
    end
    return (get(q,:compound_path,cp),get(q,:interaction_path,ip))
end

function read_database_pcsaft(q::NamedTuple)
    cp,ip = database_paths(q)
    return (converged=true,compdatabase=read_compounds(cp),
            compdatabase_interac=read_interactions(ip))
end

function selected_records(q)
    db = read_database_pcsaft(q)
    lookup = Dict(v.name=>v for v in db.compdatabase)
    names = [strip(String(s)) for s in q.species]
    isempty(names) && throw(ArgumentError("species cannot be empty"))
    length(unique(names)) == length(names) || throw(ArgumentError("duplicate species"))
    records = NamedTuple[]
    for s in names
        haskey(lookup,s) || throw(ArgumentError("species $s is absent from the selected database"))
        push!(records,lookup[s])
    end
    return names,records,db.compdatabase_interac
end

function extract_species_prop(q::NamedTuple)
    names,records,inter = selected_records(q)
    # x is undefined in the native extraction routine, represented by -99.
    props = [merge(v,(x=-99.0,)) for v in records]
    return (converged=true,species_prop=props)
end

function named_model(q,T)
    names,records,inter = selected_records(q)
    n = length(names)
    x = composition(q.x,n)
    any(v -> v.assoflag != 0,records) &&
        throw(ArgumentError("association is unfinished in the supplied source"))
    K = zeros(n,n)
    B = zeros(n,n)
    for i in 1:n, j in i+1:n
        found = false
        for v in inter
            if (v.name1==names[i] && v.name2==names[j]) ||
               (v.name2==names[i] && v.name1==names[j])
                K[i,j] = K[j,i] = v.a+v.b*1e-4*T
                B[i,j] = B[j,i] = v.b*1e-4
                found = true
                break
            end
        end
        found || throw(ArgumentError("missing interaction for $(names[i]) / $(names[j])"))
    end
    p = parameters([v.numseg for v in records],[v.segdiam for v in records],
                   [v.segenerg for v in records],K)
    M = [1000*v.molmass for v in records]
    return (names=names,x=x,p=p,M=M,B=B)
end

function named_pressure(q,T,rho)
    T = positive(T,"T_K")
    rho = positive(rho,"rho_kg_m3")
    v = named_model(q,T)
    molrho = rho/(sum(v.x .* v.M)/1000)
    return evaluate_pressure(T,molrho,v.x,v.p.m,v.p.s,v.p.e,v.p.K)
end

function named_state(q,T; rho_mass=nothing)
    T = positive(T,"T_K")
    v = named_model(q,T)
    ph = phase_name(q.phase)
    if rho_mass === nothing
        r = evaluate_state(T,q.P_Pa,v.x,v.p.m,v.p.s,v.p.e,v.M,v.p.K,ph)
    else
        rho = positive(rho_mass,"rho_kg_m3")
        c = context(T,v.x,v.p)
        eta = rho/(sum(v.x .* v.M)/1000)*c.c
        0 < eta < ETA_MAX || throw(ArgumentError("packing fraction outside model domain"))
        r = state_at_eta(c,eta,v.M)
    end
    if r.converged && any(t -> t != 0,v.B)
        # Include the supplied temperature-dependent interaction correlation
        # in caloric derivatives. Explicit-parameter APIs hold kij fixed.
        h = 1e-4*T
        af(t) = named_pressure(q,t,r.rho_kg_m3).Ares_J_mol/(R*t)
        at = (af(T-2h)-8af(T-h)+8af(T+h)-af(T+2h))/(12h)
        ar = r.Ares_J_mol/(R*T)
        H = R*T*(-T*at+r.Z-1)
        Sv = R*(-T*at-ar)
        r = merge(r,(Hres_J_mol=H,Sres_J_mol_K=Sv,
                      Sres_PT_J_mol_K=Sv+R*log(r.Z)))
    end
    return r
end

function source_fields(r)
    return merge(r,(rho=r.rho_kg_m3,rho_MKSA=r.rho_kg_m3,
        P=r.P_Pa,Psaft=r.P_Pa,T=r.T_K,
        ln_phi_k=r.lnphi,ares=r.Ares_J_mol,a_res=r.Ares_J_mol))
end

function pcsaft_PT(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    r = named_state(q,T)
    if !r.converged
        return merge(source_fields(r),(hressRT=NaN,hressRT_corrected=NaN))
    end
    # Preserve the source's optional hressRT calculation under its native name.
    # This differentiates dimensional Ares along an isobar with frozen kij.
    v = named_model(q,T)
    h = 1e-4*T
    a = evaluate_state(T-h,q.P_Pa,v.x,v.p.m,v.p.s,v.p.e,v.M,v.p.K,q.phase)
    b = evaluate_state(T+h,q.P_Pa,v.x,v.p.m,v.p.s,v.p.e,v.M,v.p.K,q.phase)
    ok = a.converged && b.converged
    hs = ok ? -(b.Ares_J_mol-a.Ares_J_mol)/(2h*R)+r.Z-1 : NaN
    return merge(source_fields(r),(hressRT=hs,
        hressRT_corrected=r.Hres_J_mol/(R*T),hressRT_converged=ok,
        converged=r.converged && ok))
end

function pcsaft_rhoT(q::NamedTuple)
    return source_fields(named_state(q,q.T_K;rho_mass=q.rho_kg_m3))
end

# Low-level pressure can legitimately be negative, so do not require log(Z).
function P_pcsaft_rho(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")
    v = named_model(q,T)
    c = context(T,v.x,v.p)
    eta = rho/(sum(v.x .* v.M)/1000)*c.c
    0 < eta < ETA_MAX || throw(ArgumentError("packing fraction outside model domain"))
    e = eos(c,eta)
    ch = chemical(c,eta)
    return (converged=isfinite(e.P) && all(isfinite,ch.muskT_k),
        Psaft=e.P,Z=e.Z,muskT_k=ch.muskT_k,ares=R*T*e.a,
        rho=rho,eta=eta,mechanically_stable=dpdeta(c,eta)>0)
end

function P_pcsaft_eta(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    eta = positive(q.eta,"eta")
    eta < ETA_MAX || throw(ArgumentError("eta exceeds close packing"))
    v = named_model(q,T)
    c = context(T,v.x,v.p)
    rho = eta/c.c * sum(v.x .* v.M)/1000
    return P_pcsaft_rho(merge(q,(rho_kg_m3=rho,)))
end

Zandmu_pcsaft_PT(q::NamedTuple) = source_fields(named_state(q,q.T_K))
Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function pcsaft_Prho(q::NamedTuple)
    P = positive(q.P_Pa,"P_Pa")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")
    phase_name(q.phase)
    guess = positive(get(q,:T_guess_K,273.0),"T_guess_K")
    bounds = get(q,:T_bounds_K,(1e-3,1e6))
    lo,hi = positive(bounds[1],"T lower bound"),positive(bounds[2],"T upper bound")
    lo < hi || throw(ArgumentError("temperature bounds must increase"))
    base = named_model(q,guess)
    function residual(t)
        v = named_model(q,t)
        c = context(t,v.x,v.p)
        eta = rho/(sum(v.x .* v.M)/1000)*c.c
        0 < eta < ETA_MAX || return NaN
        return pressure_eta(c,eta)-P
    end
    grid = sort!(unique!(vcat(exp.(collect(range(log(lo),log(hi);length=300))),
                              [clamp(guess,lo,hi)])))
    roots = Float64[]
    lastt,lastf = grid[1],residual(grid[1])
    for t in grid[2:end]
        f = residual(t)
        if isfinite(lastf) && isfinite(f) &&
           (signbit(lastf) != signbit(f) || lastf == 0 || f == 0)
            z,ok = bisect(residual,lastt,t;xtol=1e-12,ftol=max(1e-6,P*1e-10))
            ok && push!(roots,z)
        end
        lastt,lastf = t,f
    end
    isempty(roots) && return source_fields(failed_state(base.p.n,
        "no temperature root within T_bounds_K"))
    t = roots[findmin(abs.(log.(roots ./ guess)))[2]]
    r = named_state(q,t;rho_mass=rho)
    ok = r.converged && abs(r.P_Pa-P)<=max(1e-4,P*1e-8)
    return merge(source_fields(r),(converged=ok,pressure_residual_Pa=r.P_Pa-P))
end

function alphaV(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    r = named_state(q,T)
    a = named_state(q,T*(1-1e-4))
    b = named_state(q,T*(1+1e-4))
    ok = r.converged && a.converged && b.converged
    av = ok ? -(b.rho_kg_m3-a.rho_kg_m3)/(2e-4*T*r.rho_kg_m3) : NaN
    return (converged=ok,alpha_V=av,rho=r.rho_kg_m3)
end

function cpcv_ssound(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    r = named_state(q,T)
    if !r.converged
        return (converged=false,rho=NaN,Cp=NaN,Cv=NaN,ssound=NaN)
    end
    rho = r.rho_kg_m3
    v = named_model(q,T)
    Cp0 = sum(v.x[i]*ideal_cp(v.names[i],T) for i in 1:v.p.n)
    dt,dr = 1e-3*T,1e-3*rho
    a = named_pressure(q,T,rho)
    tm = named_pressure(q,T-dt,rho)
    tp = named_pressure(q,T+dt,rho)
    rm = named_pressure(q,T,rho-dr)
    rp = named_pressure(q,T,rho+dr)
    aTT = (tp.Ares_J_mol-2*a.Ares_J_mol+tm.Ares_J_mol)/dt^2
    pR = (rp.P_Pa-rm.P_Pa)/(2dr)
    pT = (tp.P_Pa-tm.P_Pa)/(2dt)
    kT = inv(rho*pR)
    av = kT*pT
    Cv = Cp0-R-T*aTT
    Msource = sum(v.M)/length(v.M)/1000
    Mweighted = sum(v.x .* v.M)/1000
    Cp_source = Cv + T*av^2/kT/rho*Msource
    Cp_corrected = Cv + T*av^2/kT/rho*Mweighted
    Cp = get(q,:corrected_molar_mass,false) ? Cp_corrected : Cp_source
    ok = isfinite(Cp) && isfinite(Cv) && Cp>0 && Cv>0 && kT>0
    sound = ok ? sqrt(Cp/Cv/kT/rho) : NaN
    return (converged=ok,rho=rho,Cp=Cp,Cv=Cv,ssound=sound,
        Cp_source=Cp_source,Cp_corrected=Cp_corrected,
        Cp0_idealgas=Cp0,k_T=kT,alpha=av,
        message=ok ? "ok" : "nonpositive heat capacity or compressibility")
end

function binary_N2CH4_demo(q::NamedTuple)
    T = positive(get(q,:T_K,110.0),"T_K")
    names = get(q,:species,["N2","CH4"])
    length(names)==2 || throw(ArgumentError("binary diagram requires two species"))
    grid = if haskey(q,:x_grid)
        Float64.(q.x_grid)
    elseif haskey(q,:x)
        [composition(q.x,2)[1]]
    else
        collect(range(0.0001,0.999;length=3000))[1:end-1]
    end
    xs,ys,ps,rl,rv = Float64[],Float64[],Float64[],Float64[],Float64[]
    initial = nothing
    for z in grid
        0 <= z <= 1 || throw(ArgumentError("invalid liquid composition grid"))
        qq = merge(q,(species=names,x=[z,1-z]))
        v = named_model(qq,T)
        b = bubble_core(T,v.x,v.p,v.M;initial=initial)
        if !b.converged
            return (converged=false,x=xs,y=ys,P=ps,P_bar=ps/1e5,
                rho_L=rl,rho_V=rv,failed_x=z,message=b.message)
        end
        push!(xs,z); push!(ys,b.y_vapor[1]); push!(ps,b.P_Pa)
        push!(rl,b.rho_liquid_mol_m3*sum(v.x .* v.M)/1000)
        push!(rv,b.rho_vapor_mol_m3*sum(b.y_vapor .* v.M)/1000)
        initial = (b.P_Pa,b.y_vapor[1])
    end
    return (converged=true,x=xs,y=ys,P=ps,P_bar=ps/1e5,rho_L=rl,rho_V=rv)
end

function pcsaft_demo(q::NamedTuple)
    common = merge(q,(species=["N2","CH4"],x=[0.2,0.8],T_K=90.,P_Pa=1.5e5))
    vapor = Zandmu_pcsaft_PT(merge(common,(phase="vapor",)))
    liquid = Zandmu_pcsaft_PT(merge(common,(phase="liquid",)))
    if get(q,:database,"source") != "cordier2021"
        return (converged=vapor.converged && liquid.converged,
            vapor=vapor,liquid=liquid,ternary=nothing,
            message="ternary demonstration requires the explicit cordier2021 database")
    end
    ternq = merge(q,(species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],
                    T_K=90.,P_Pa=1.5e5,phase="liquid"))
    ternary = Zandmu_pcsaft_PT(ternq)
    inverse = ternary.converged ?
        pcsaft_Prho(merge(ternq,(rho_kg_m3=ternary.rho,))) : nothing
    return (converged=vapor.converged && liquid.converged &&
            ternary.converged && inverse !== nothing && inverse.converged,
            vapor=vapor,liquid=liquid,ternary=ternary,inverse=inverse)
end