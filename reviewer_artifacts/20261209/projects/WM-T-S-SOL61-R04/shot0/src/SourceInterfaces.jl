function read_database_pcsaft(q::NamedTuple)
    dir = get(q,:database_dir,DEFAULT_DATABASE)
    compounds = NamedTuple[]
    interactions = NamedTuple[]
    seen = Set{String}()
    for line in eachline(joinpath(dir,"COMPOUNDS_DATA_PC-SAFT_withASSO.data"))
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        p = split(s;limit=9)
        length(p) >= 8 || throw(ArgumentError("invalid compound database row"))
        name = String(p[1])
        name in seen && throw(ArgumentError("duplicate compound: $name"))
        push!(seen,name)
        prop = (name=name,molmass=parse(Float64,p[2]),numseg=parse(Float64,p[3]),
                segdiam=parse(Float64,p[4]),segenerg=parse(Float64,p[5]),
                assoflag=parse(Int,p[6]),assenerg=parse(Float64,p[7]),
                assvol=parse(Float64,p[8]),ref=length(p)==9 ? String(p[9]) : "")
        all(v -> isfinite(v) && v > 0,
            (prop.molmass,prop.numseg,prop.segdiam,prop.segenerg)) ||
            throw(ArgumentError("invalid compound parameters for $name"))
        push!(compounds,prop)
    end
    pairseen = Set{Tuple{String,String}}()
    for line in eachline(joinpath(dir,"COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"))
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        p = split(s;limit=5)
        length(p) >= 4 || throw(ArgumentError("invalid interaction database row"))
        n1,n2 = String(p[1]),String(p[2])
        pair = n1 <= n2 ? (n1,n2) : (n2,n1)
        pair in pairseen && throw(ArgumentError("duplicate unordered interaction pair $pair"))
        push!(pairseen,pair)
        aa,bb = parse(Float64,p[3]),parse(Float64,p[4])
        all(isfinite,(aa,bb)) || throw(ArgumentError("nonfinite interaction parameters"))
        push!(interactions,(name1=n1,name2=n2,a=aa,b=bb,
                            ref=length(p)==5 ? String(p[5]) : ""))
    end
    isempty(compounds) && throw(ArgumentError("empty compound database"))
    (compdatabase=compounds,compdatabase_interac=interactions,converged=true)
end

function source_names(q)
    q.species isa AbstractVector && !isempty(q.species) ||
        throw(ArgumentError("species must be a nonempty vector"))
    String.(strip.(q.species))
end

function selected_properties(q)
    names = source_names(q)
    db = read_database_pcsaft(q)
    props = NamedTuple[]
    for name in names
        j = findfirst(p -> p.name == name,db.compdatabase)
        j === nothing && throw(ArgumentError("species $name is absent from the supplied database"))
        push!(props,db.compdatabase[j])
    end
    names,props,db
end

function extract_species_prop(q::NamedTuple)
    names,props,db = selected_properties(q)
    # Retain the source extraction routine's undefined-field sentinels.
    out = [(name=p.name,x=-99.0,molmass=p.molmass,numseg=p.numseg,
            segdiam=p.segdiam,segenerg=p.segenerg,assoflag=-99,
            assenerg=-99.0,assvol=-99.0) for p in props]
    (species_prop=out,converged=true)
end

function named_model(q)
    names,props,db = selected_properties(q)
    nc = length(names)
    x = composition(q.x,nc)
    aa,bb = zeros(nc,nc),zeros(nc,nc)
    for i in 1:nc, j in i+1:nc
        names[i] == names[j] && continue
        k = findfirst(p -> (p.name1==names[i] && p.name2==names[j]) ||
                           (p.name1==names[j] && p.name2==names[i]),
                      db.compdatabase_interac)
        k === nothing &&
            throw(ArgumentError("missing interaction parameters for $(names[i]), $(names[j])"))
        row = db.compdatabase_interac[k]
        aa[i,j]=aa[j,i]=row.a
        bb[i,j]=bb[j,i]=row.b
    end
    M = make_model([p.numseg for p in props],[p.segdiam for p in props],
                   [p.segenerg for p in props],aa;b=bb)
    mass = [p.molmass*1000 for p in props]
    names,x,M,mass
end

function native_state(s)
    merge(s,(rho=s.rho_kg_m3,rho_MKSA=s.rho_kg_m3,P=s.P_Pa,
             Psaft=s.P_Pa,T=s.T_K,ln_phi_k=s.lnphi,
             ares=s.Ares_J_mol,a_res=s.Ares_J_mol))
end

function named_state(q)
    names,x,M,mass = named_model(q)
    T,P = positive(q.T_K,"T_K"),positive(q.P_Pa,"P_Pa")
    ph = phase_checked(q.phase;stable=false)
    solve_state(T,P,x,M,mass,ph),x,M,mass
end

function pcsaft_PT(q::NamedTuple)
    s,x,M,mass = named_state(q)
    # Native optional output: reproduce the source's derivative of dimensional
    # Ares at constant P, with kij frozen at the central temperature.
    hlegacy = NaN
    good = s.converged
    if good
        T,P = s.T_K,s.P_Pa
        MM = frozen_model(M,T)
        ph = String(q.phase)
        s1 = solve_state(T*(1-1e-4),P,x,MM,mass,ph)
        s2 = solve_state(T*(1+1e-4),P,x,MM,mass,ph)
        good = good && s1.converged && s2.converged
        if good
            hlegacy = -(s2.Ares_J_mol-s1.Ares_J_mol)/(2e-4*T*R)+s.Z-1
        end
    end
    merge(native_state(s),(hressRT=hlegacy,
          hressRT_corrected=s.Hres_J_mol/(R*s.T_K),
          converged=good,status=good ? "ok" : "state or source enthalpy derivative failed"))
end

function pcsaft_rhoT(q::NamedTuple)
    names,x,M,mass = named_model(q)
    T = positive(q.T_K,"T_K")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")
    phase_checked(q.phase;stable=false)
    rhom = rho/(sum(x.*mass)/1000)
    native_state(state_at(T,rhom,x,M,mass))
end

function P_pcsaft_rho(q::NamedTuple)
    names,x,M,mass = named_model(q)
    T = positive(q.T_K,"T_K")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")
    rhom = rho/(sum(x.*mass)/1000)
    p = pressure_at(T,rhom,x,M)
    if p.Z > 0
        return native_state(state_at(T,rhom,x,M,mass))
    end
    # The native pressure routine can evaluate negative pressure. Fugacity at
    # such a point is undefined, but pressure, Ares and mu remain callable.
    s = state_at(T,rhom,x,M,mass)
    merge(native_state(s),(converged=all(isfinite,(p.P_Pa,p.Z,p.Ares_J_mol)),
                          status="EOS evaluated; fugacity undefined because Z is nonpositive"))
end

function P_pcsaft_eta(q::NamedTuple)
    names,x,M,mass = named_model(q)
    T = positive(q.T_K,"T_K")
    eta = positive(q.eta,"eta")
    eta < ETA_MAX || throw(DomainError(eta,"packing fraction exceeds closest packing"))
    factor,curve = eta_curve(T,x,M)
    s = state_at(T,eta*factor,x,M,mass)
    merge(native_state(s),(converged=all(isfinite,(s.P_Pa,s.Z,s.Ares_J_mol)),
                          status=s.Z > 0 ? "ok" : "fugacity undefined because Z is nonpositive"))
end

function Zandmu_pcsaft_PT(q::NamedTuple)
    s,x,M,mass = named_state(q)
    native_state(s)
end

function pcsaft_Prho(q::NamedTuple)
    names,x,M,mass = named_model(q)
    P = positive(q.P_Pa,"P_Pa")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")
    phase_checked(q.phase;stable=false)
    rhom = rho/(sum(x.*mass)/1000)
    f(T) = try
        (pressure_at(T,rhom,x,M).P_Pa-P)/P
    catch e
        e isa DomainError || rethrow()
        NaN
    end
    # Source started at 273 K. Select the bracketed root nearest that value.
    temperatures = sort(unique(vcat(
        exp.(range(log(0.1),log(1e5),length=240)),[273.0])))
    roots = Float64[]
    ff = f.(temperatures)
    for j in 1:length(temperatures)-1
        if isfinite(ff[j]) && isfinite(ff[j+1]) &&
           (abs(ff[j]) < 1e-10 || signbit(ff[j]) != signbit(ff[j+1]))
            t = bisect(f,temperatures[j],temperatures[j+1];ftol=1e-10)
            t === nothing || push!(roots,t)
        end
    end
    if isempty(roots)
        return native_state(failed_state(NaN,P,length(x),"no temperature root found in 0.1--100000 K"))
    end
    t = roots[argmin(abs.(roots .- 273.0))]
    s = state_at(t,rhom,x,M,mass)
    err = abs(s.P_Pa/P-1)
    merge(native_state(s),(temperature_roots_K=roots,pressure_relative_error=err,
                          converged=s.converged && err < 1e-7))
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    s,x,M,mass = named_state(q)
    T,P,ph = positive(q.T_K,"T_K"),positive(q.P_Pa,"P_Pa"),String(q.phase)
    s1 = solve_state(T*(1-1e-4),P,x,M,mass,ph)
    s2 = solve_state(T*(1+1e-4),P,x,M,mass,ph)
    ok = s.converged && s1.converged && s2.converged
    alpha = ok ? -(s2.rho_kg_m3-s1.rho_kg_m3)/(2e-4*T*s.rho_kg_m3) : NaN
    (alpha_V=alpha,rho=s.rho_kg_m3,converged=ok && isfinite(alpha),
     status=ok ? "ok" : "density derivative failed")
end

function cpcv_ssound(q::NamedTuple)
    s,x,M,mass = named_state(q)
    T = positive(q.T_K,"T_K")
    if !s.converged
        return (rho=NaN,Cp=NaN,Cv=NaN,ssound=NaN,k_T=NaN,alpha=NaN,
                converged=false,status=s.status)
    end
    names = source_names(q)
    cp0 = sum(x[i]*ideal_cp(names[i],T) for i in eachindex(x))
    pd = 1e-3
    r = s.rho_mol_m3
    p0 = pressure_at(T,r,x,M)
    pt1 = pressure_at(T*(1-pd),r,x,M)
    pt2 = pressure_at(T*(1+pd),r,x,M)
    pr1 = pressure_at(T,r*(1-pd),x,M)
    pr2 = pressure_at(T,r*(1+pd),x,M)
    att = (pt2.Ares_J_mol-2*p0.Ares_J_mol+pt1.Ares_J_mol)/(T*pd)^2
    dpdr = (pr2.P_Pa-pr1.P_Pa)/(2*r*pd)
    dpdt = (pt2.P_Pa-pt1.P_Pa)/(2*T*pd)
    kt = 1/(r*dpdr)
    al = kt*dpdt
    cv = cp0-R-T*att
    # Default preserves the source's arithmetic, rather than mole-weighted,
    # mean mass in the Cp-Cv conversion. The corrected option is explicit.
    corrected = get(q,:corrected_mass,false)
    mbar = corrected ? sum(x.*mass)/1000 : sum(mass)/length(mass)/1000
    cp = cv+T*al^2/kt/s.rho_kg_m3*mbar
    w2 = cp/cv/kt/s.rho_kg_m3
    ok = all(isfinite,(kt,al,cp,cv,w2)) && kt > 0 && cv > 0 && cp > 0 && w2 > 0
    (rho=s.rho_kg_m3,Cp=cp,Cv=cv,ssound=ok ? sqrt(w2) : NaN,
     k_T=kt,alpha=al,Cp0_idealgas=cp0,molmass_average=mbar,
     converged=ok,corrected_mass=corrected,
     status=ok ? "ok" : "nonpositive capacity, compressibility or sound-speed square")
end

function univ_cst(q::NamedTuple)
    (a=copy(transpose(A)),b=copy(transpose(B)),converged=true)
end

function resol_sys2x2(q::NamedTuple)
    a,b = Float64.(q.A),Float64.(q.B)
    size(a)==(2,2) && length(b)==2 || throw(ArgumentError("requires a 2 by 2 matrix and length-2 vector"))
    all(isfinite,a) && all(isfinite,b) || throw(ArgumentError("nonfinite linear system"))
    det = a[1,1]*a[2,2]-a[2,1]*a[1,2]
    det != 0 || throw(ArgumentError("singular 2 by 2 system"))
    out = [(b[1]*a[2,2]-b[2]*a[1,2])/det,
           (a[1,1]*b[2]-a[2,1]*b[1])/det]
    (X=out,det=det,converged=all(isfinite,out))
end

function intext_linear(q::NamedTuple)
    x,y = Float64.(q.x),Float64.(q.y)
    length(x)==length(y) && length(x)>=2 ||
        throw(ArgumentError("interpolation arrays must have equal lengths of at least two"))
    all(isfinite,x) && all(isfinite,y) && all(diff(x).>0) ||
        throw(ArgumentError("interpolation grid must be finite and strictly increasing"))
    z = Float64(q.x0)
    isfinite(z) || throw(ArgumentError("x0 must be finite"))
    i = clamp(searchsortedlast(x,z),1,length(x)-1)
    a = (y[i+1]-y[i])/(x[i+1]-x[i])
    (y0=y[i]+a*(z-x[i]),dydx0=a,d2ydx20=0.0,
     extrapolated=z<x[1] || z>x[end],converged=true)
end

function binary_N2CH4_demo(q::NamedTuple)
    names,x,M,mass = named_model(q)
    names == ["N2","CH4"] || throw(ArgumentError("this demo expects species [N2, CH4]"))
    T = positive(q.T_K,"T_K")
    NN = Int(get(q,:N_N2,3000))
    NN >= 2 || throw(ArgumentError("N_N2 must be at least two"))
    x1 = Float64(get(q,:x_N2_1,0.0001))
    x2 = Float64(get(q,:x_N2_2,0.999))
    0 < x1 < x2 < 1 || throw(ArgumentError("invalid diagram composition limits"))
    step = (x2-x1)/(NN-1)
    liquid = Float64[]
    vapor = Float64[]
    pressures = Float64[]
    guess = (100.0,0.99999)
    laststatus = "ok"
    for i in 0:NN-2
        xx = [x1+i*step,1-x1-i*step]
        s = bubble_solve(T,xx,frozen_model(M,T),mass;initial=guess)
        if !s.converged
            laststatus = s.status
            break
        end
        push!(liquid,xx[1]); push!(vapor,s.y_vapor[1])
        push!(pressures,s.P_Pa/onebar_in_Pa)
        guess = (s.P_Pa,s.y_vapor[1])
    end
    (x=liquid,y=vapor,P=pressures,T=T,completed_points=length(liquid),
     converged=length(liquid)==NN-1,status=laststatus)
end

function pcsaft_demo(q::NamedTuple)
    base = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=1.5e5,
            database_dir=get(q,:database_dir,DEFAULT_DATABASE))
    vapor = pcsaft_PT(merge(base,(phase="vapor",)))
    liquid = pcsaft_PT(merge(base,(phase="liquid",)))
    inverse = liquid.converged ?
        pcsaft_Prho(merge(base,(phase="liquid",rho_kg_m3=liquid.rho))) :
        native_state(failed_state(NaN,base.P_Pa,2,"liquid calculation failed"))
    (vapor=vapor,liquid=liquid,inverse=inverse,
     ternary_supported=false,
     ternary_reason="C2H6 and its pair parameters are absent from the assigned database slice",
     converged=vapor.converged && liquid.converged && inverse.converged)
end