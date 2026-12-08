function read_database_pcsaft(q::NamedTuple)
    compounds_file = get(q, :compounds_file,
        joinpath(DATA_DIR, "COMPOUNDS_DATA_PC-SAFT_withASSO.data"))
    interactions_file = get(q, :interactions_file,
        joinpath(DATA_DIR, "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"))
    compounds = NamedTuple[]
    names = Set{String}()
    for line in eachline(compounds_file)
        text = strip(line)
        (isempty(text) || startswith(text, "#")) && continue
        f = split(text; limit=9)
        length(f) >= 8 || throw(ArgumentError("malformed compound data row"))
        name = String(f[1])
        name in names && throw(ArgumentError("duplicate compound $name"))
        push!(names, name)
        row = (name=name, molmass=parse(Float64,f[2]),
               numseg=parse(Float64,f[3]), segdiam=parse(Float64,f[4]),
               segenerg=parse(Float64,f[5]), assoflag=parse(Int,f[6]),
               assenerg=parse(Float64,f[7]), assvol=parse(Float64,f[8]),
               ref=length(f) == 9 ? String(f[9]) : "")
        positive(row.molmass, "database molmass")
        positive(row.numseg, "database numseg")
        positive(row.segdiam, "database segdiam")
        positive(row.segenerg, "database segenerg")
        push!(compounds, row)
    end
    pairs = Set{Tuple{String,String}}()
    inter = NamedTuple[]
    for line in eachline(interactions_file)
        text = strip(line)
        (isempty(text) || startswith(text, "#")) && continue
        f = split(text; limit=5)
        length(f) >= 4 || throw(ArgumentError("malformed interaction row"))
        s1, s2 = String(f[1]), String(f[2])
        key = s1 <= s2 ? (s1,s2) : (s2,s1)
        key in pairs && throw(ArgumentError("duplicate or reversed interaction pair $key"))
        push!(pairs, key)
        a, b = parse(Float64,f[3]), parse(Float64,f[4])
        isfinite(a) && isfinite(b) || throw(ArgumentError("nonfinite interaction"))
        push!(inter, (name1=s1, name2=s2, a=a, b=b,
                      ref=length(f) == 5 ? String(f[5]) : ""))
    end
    dataset = get(q, :dataset, "source")
    if dataset == "titan2021"
        "C2H6" in names && throw(ArgumentError("C2H6 already present; do not overlay Titan supplement"))
        push!(compounds, (name="C2H6", molmass=30.0690e-3, numseg=1.6114,
            segdiam=3.5245, segenerg=190.9926, assoflag=0, assenerg=0.0,
            assvol=0.0, ref="Cordier et al. 2021, Table 1 and page 4"))
        push!(inter, (name1="C2H6",name2="N2",a=0.07,b=0.0,
                      ref="Cordier et al. 2021, page 4"))
        push!(inter, (name1="C2H6",name2="CH4",a=0.0,b=0.0,
                      ref="Cordier et al. 2021, page 4"))
    elseif dataset != "source"
        throw(ArgumentError("dataset must be source or titan2021"))
    end
    return (compdatabase=compounds, compdatabase_interac=inter, converged=true)
end

function extract_species_prop(q::NamedTuple)
    db = read_database_pcsaft(q)
    rows = Dict(v.name => v for v in db.compdatabase)
    output = NamedTuple[]
    for name0 in q.species
        name = strip(String(name0))
        haskey(rows,name) || throw(ArgumentError("species $name absent from supplied database"))
        r = rows[name]
        push!(output, (name=name, x=-99.0, molmass=r.molmass,
                       numseg=r.numseg, segdiam=r.segdiam, segenerg=r.segenerg,
                       assoflag=-99, assenerg=-99.0, assvol=-99.0))
    end
    return (species_prop=output, converged=true)
end

function named_setup(q)
    db = read_database_pcsaft(q)
    rows = Dict(v.name => v for v in db.compdatabase)
    species = [strip(String(s)) for s in q.species]
    isempty(species) && throw(ArgumentError("empty species list"))
    length(unique(species)) == length(species) ||
        throw(ArgumentError("repeated named species; combine their fractions"))
    all(s -> haskey(rows,s), species) ||
        throw(ArgumentError("species absent from selected supplied database"))
    props = [rows[s] for s in species]
    any(r -> r.assoflag != 0, props) &&
        throw(ArgumentError("association is unfinished in the source and is unsupported"))
    p = parameters([r.numseg for r in props], [r.segdiam for r in props],
                   [r.segenerg for r in props], [1000r.molmass for r in props])
    x = composition(q.x, length(species))
    ca = zeros(length(species),length(species))
    cb = similar(ca)
    fill!(cb,0.0)
    for i in eachindex(species), j in i+1:length(species)
        found = findfirst(r -> (r.name1 == species[i] && r.name2 == species[j]) ||
                             (r.name2 == species[i] && r.name1 == species[j]),
                          db.compdatabase_interac)
        found === nothing && throw(ArgumentError("missing supplied interaction for $(species[i])/$(species[j])"))
        r = db.compdatabase_interac[found]
        ca[i,j] = ca[j,i] = r.a
        cb[i,j] = cb[j,i] = r.b
    end
    kfun(t) = ca .+ (1e-4*t) .* cb
    return (p=p, x=x, species=species, kfun=kfun)
end

function native_state(s)
    return merge(s, (rho=s.rho_kg_m3, P=s.P_Pa, T=s.T_K,
                     ln_phi_k=s.lnphi, ln_phi=s.lnphi,
                     ares=s.Ares_J_mol, a_res=s.Ares_J_mol,
                     hressRT=s.Hres_J_mol/(R*s.T_K)))
end

function pcsaft_PT(q::NamedTuple)
    setup = named_setup(q)
    T, P = positive(q.T_K,"T_K"), positive(q.P_Pa,"P_Pa")
    ph = checkphase(q.phase; stable=false)
    return native_state(state_at(T,P,setup.x,setup.p,setup.kfun,ph))
end

function pcsaft_rhoT(q::NamedTuple)
    setup = named_setup(q)
    checkphase(q.phase; stable=false)
    T = positive(q.T_K,"T_K")
    rho_mass = positive(q.rho_kg_m3,"rho_kg_m3")
    rho = rho_mass / (sum(setup.x .* setup.p.mass)/1000)
    return native_state(thermo(T,rho,setup.x,setup.p,setup.kfun))
end

P_pcsaft_rho(q::NamedTuple) = merge(pcsaft_rhoT(q), (Psaft=pcsaft_rhoT_pressure(q),))

function pcsaft_rhoT_pressure(q)
    setup = named_setup(q)
    T = positive(q.T_K,"T_K")
    rho = positive(q.rho_kg_m3,"rho_kg_m3") / (sum(setup.x .* setup.p.mass)/1000)
    return pressure_result(T,rho,setup.x,setup.p,setup.kfun(T)).P_Pa
end

function P_pcsaft_eta(q::NamedTuple)
    setup = named_setup(q)
    T = positive(q.T_K,"T_K")
    e = positive(q.eta,"eta")
    e <= ETA_MAX || throw(ArgumentError("eta exceeds closest packing"))
    rho = e * density_scale(T,setup.x,setup.p)
    s = native_state(thermo(T,rho,setup.x,setup.p,setup.kfun))
    return merge(s, (Psaft=s.P,))
end

Zandmu_pcsaft_PT(q::NamedTuple) = pcsaft_PT(q)

function pcsaft_Prho(q::NamedTuple)
    setup = named_setup(q)
    checkphase(q.phase; stable=false)
    P = positive(q.P_Pa,"P_Pa")
    rho_mass = positive(q.rho_kg_m3,"rho_kg_m3")
    rho = rho_mass/(sum(setup.x .* setup.p.mass)/1000)
    guess = positive(get(q,:T_guess_K,273.0),"T_guess_K")
    function f(logT)
        T = exp(logT)
        eta = rho/density_scale(T,setup.x,setup.p)
        0 < eta <= ETA_MAX || return NaN
        z = kernel(T,rho,setup.x,setup.p,setup.kfun(T))
        return R*T*rho*z.Z/P - 1
    end
    nodes = collect(range(log(0.1),log(1e6),length=450))
    fs = f.(nodes)
    candidates = NamedTuple[]
    for i in 1:length(nodes)-1
        if opposite(fs[i],fs[i+1]) || abs(fs[i]) < 1e-11
            r = abs(fs[i]) < 1e-11 ? (root=nodes[i],converged=true,iterations=0) :
                bisect(f,nodes[i],nodes[i+1])
            r.converged && push!(candidates,r)
        end
    end
    isempty(candidates) && return native_state(failed_state(length(setup.x);
        reason="no temperature root in bounded 0.1--1e6 K search"))
    r = candidates[argmin([abs(c.root-log(guess)) for c in candidates])]
    s = thermo(exp(r.root),rho,setup.x,setup.p,setup.kfun)
    return merge(native_state(s), (iterations=r.iterations,
                 pressure_relative_error=s.P_Pa/P-1))
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    s = pcsaft_PT(q)
    s1 = pcsaft_PT(merge(q,(T_K=T*(1-1e-4),)))
    s2 = pcsaft_PT(merge(q,(T_K=T*(1+1e-4),)))
    ok = s.converged && s1.converged && s2.converged
    value = ok ? -(s2.rho-s1.rho)/(2e-4*T*s.rho) : NaN
    return (alpha_V=value,rho=s.rho,converged=ok && isfinite(value),
            reason=ok ? "" : "density solve failed during expansion derivative")
end

function cpcv_ssound(q::NamedTuple)
    setup = named_setup(q)
    T = positive(q.T_K,"T_K")
    s = pcsaft_PT(q)
    s.converged || return (rho=NaN,Cp=NaN,Cv=NaN,ssound=NaN,
                           converged=false,reason=s.reason)
    rho = s.rho_mol_m3
    h = 1e-3
    function at(t,n)
        z = kernel(t,n,setup.x,setup.p,setup.kfun(t))
        return (a=R*t*z.a,P=R*t*n*z.Z)
    end
    a0 = at(T,rho)
    t1, t2 = at(T*(1-h),rho), at(T*(1+h),rho)
    n1, n2 = at(T,rho*(1-h)), at(T,rho*(1+h))
    aTT = (t2.a-2a0.a+t1.a)/(h*T)^2
    Pn = (n2.P-n1.P)/(2h*rho)
    PT = (t2.P-t1.P)/(2h*T)
    kT = inv(rho*Pn)
    alpha = kT*PT
    cp0 = sum(setup.x[i]*ideal_cp(setup.species[i],T) for i in eachindex(setup.x))
    Cv = cp0-R-T*aTT
    mass = get(q,:legacy_molar_average,false) ?
        sum(setup.p.mass)/length(setup.x)/1000 :
        sum(setup.x .* setup.p.mass)/1000
    Cp = Cv + T*alpha^2/kT/s.rho*mass
    speed2 = Cp/Cv/kT/s.rho
    ok = all(isfinite,(Cp,Cv,kT,alpha,speed2)) && kT > 0 && Cv > 0 && speed2 >= 0
    return (rho=s.rho,Cp=Cp,Cv=Cv,ssound=ok ? sqrt(speed2) : NaN,
            Cp0_idealgas=cp0,k_T=kT,alpha=alpha,converged=ok,
            reason=ok ? "" : "unstable derivative or nonpositive heat capacity/sound square")
end

# Explicit reproducer for the source's optional enthalpy calculation:
# dimensional Ares differentiated at fixed P, with kij frozen at central T.
function source_enthalpy(q::NamedTuple)
    setup = named_setup(q)
    T, P = positive(q.T_K,"T_K"), positive(q.P_Pa,"P_Pa")
    ph = checkphase(q.phase;stable=false)
    k = setup.kfun(T)
    frozen(t) = k
    s = state_at(T,P,setup.x,setup.p,frozen,ph)
    s1 = state_at(T*(1-1e-4),P,setup.x,setup.p,frozen,ph)
    s2 = state_at(T*(1+1e-4),P,setup.x,setup.p,frozen,ph)
    ok = s.converged && s1.converged && s2.converged
    value = ok ? -(s2.Ares_J_mol-s1.Ares_J_mol)/(2e-4*T*R)+s.Z-1 : NaN
    return (hressRT=value,converged=ok,reason=ok ? "" : "density solve failed")
end

function resol_sys2x2(q::NamedTuple)
    a, b = Float64.(q.A), Float64.(q.B)
    size(a) == (2,2) && length(b) == 2 ||
        throw(ArgumentError("expected 2 by 2 A and length-two B"))
    all(isfinite,a) && all(isfinite,b) || throw(ArgumentError("nonfinite system"))
    det = a[1,1]*a[2,2]-a[2,1]*a[1,2]
    det != 0 || throw(ArgumentError("singular 2 by 2 system"))
    X = [(b[1]*a[2,2]-b[2]*a[1,2])/det,
         (a[1,1]*b[2]-a[2,1]*b[1])/det]
    return (X=X,converged=all(isfinite,X))
end

function binary_N2CH4_demo(q::NamedTuple)
    T = positive(get(q,:T_K,110.0),"T_K")
    species = get(q,:species,["N2","CH4"])
    length(species) == 2 || throw(ArgumentError("binary diagram requires two species"))
    n = Int(get(q,:npoints,3000))
    n >= 2 || throw(ArgumentError("npoints must be >= 2"))
    limits = get(q,:x_limits,(0.0001,0.999))
    0 < limits[1] < limits[2] < 1 || throw(ArgumentError("invalid diagram composition limits"))
    setup = named_setup(merge(q,(species=species,x=[0.5,0.5])))
    xs = collect(range(limits[1],limits[2],length=n))[1:end-1]
    liquid = Vector{Vector{Float64}}()
    vapor = Vector{Vector{Float64}}()
    seed = nothing
    for xi in xs
        result = bubble_solve(T,[xi,1-xi],setup.p,setup.kfun;seed=seed)
        result.converged || return (liquid=liquid,vapor=vapor,converged=false,
                                    reason=result.reason,failed_x=xi)
        push!(liquid,[xi,result.P_Pa/1e5])
        push!(vapor,[result.y_vapor[1],result.P_Pa/1e5])
        seed = (result.P_Pa,result.y_vapor[1])
    end
    if haskey(q,:output_dir)
        mkpath(q.output_dir)
        for (filename,rows,label) in (
            ("binary_diag_N2CH4_L.dat",liquid,"x1 liquid"),
            ("binary_diag_N2CH4_V.dat",vapor,"y1 vapor"))
            open(joinpath(q.output_dir,filename),"w") do io
                println(io,"# PC-SAFT-Titan; T = $T K; $(join(species, ','))")
                println(io,"# $label     P (bar)")
                for row in rows
                    @printf(io,"%15.7e %15.7e\n",row[1],row[2])
                end
            end
        end
    end
    return (liquid=liquid,vapor=vapor,converged=true,reason="")
end

function pcsaft_demo(q::NamedTuple)
    base = merge(q,(species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=1.5e5))
    vapor = pcsaft_PT(merge(base,(phase="vapor",)))
    liquid = pcsaft_PT(merge(base,(phase="liquid",)))
    if get(q,:dataset,"source") == "titan2021"
        ternaryq = merge(q,(species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],
                           T_K=90.0,P_Pa=1.5e5,phase="liquid"))
        ternary = pcsaft_PT(ternaryq)
        inverse = ternary.converged ?
            pcsaft_Prho(merge(ternaryq,(rho_kg_m3=ternary.rho,))) :
            native_state(failed_state(3))
        return (vapor=vapor,liquid=liquid,ternary=ternary,T_Prho=inverse.T,
                converged=vapor.converged && liquid.converged &&
                          ternary.converged && inverse.converged)
    end
    return (vapor=vapor,liquid=liquid,ternary=nothing,T_Prho=NaN,
            converged=vapor.converged && liquid.converged,
            reason="source database has no C2H6; ternary example requires dataset=titan2021")
end

function association_terms(q::NamedTuple)
    return (converged=false,reason="unfinished and disabled in supplied source",
            Zassoc=NaN,muskT_k_assoc=fill(NaN,length(get(q,:species,String[]))))
end