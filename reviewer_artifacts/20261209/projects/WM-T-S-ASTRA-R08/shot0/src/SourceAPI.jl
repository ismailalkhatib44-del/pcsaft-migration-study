function read_database_pcsaft(q::NamedTuple)
    dir = get(q,:database_dir,DATA_DIR)
    cpfile = joinpath(dir,"COMPOUNDS_DATA_PC-SAFT_withASSO.data")
    kifile = joinpath(dir,"COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data")
    compounds = NamedTuple[]
    interactions = NamedTuple[]
    names = Set{String}()
    pairs = Set{Tuple{String,String}}()
    for line in eachline(cpfile)
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        f = split(s;limit=9)
        length(f) >= 8 || throw(ArgumentError("malformed compound database row"))
        name = String(f[1])
        name in names && throw(ArgumentError("duplicate compound $name"))
        push!(names,name)
        mass,m,sig,epsi = parse.(Float64,f[2:5])
        flag = parse(Int,f[6])
        ae,av = parse.(Float64,f[7:8])
        all(v -> isfinite(v) && v > 0,(mass,m,sig,epsi)) ||
            throw(ArgumentError("invalid compound parameters"))
        push!(compounds,(name=name,molmass=mass,numseg=m,segdiam=sig,se genergy=epsi))
    end
    # Construct the final records in a second pass, including association
    # metadata and complete reference strings.
    empty!(compounds)
    for line in eachline(cpfile)
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        f = split(s;limit=9)
        push!(compounds,(name=String(f[1]),molmass=parse(Float64,f[2]),
            numseg=parse(Float64,f[3]),segdiam=parse(Float64,f[4]),
            segenerg=parse(Float64,f[5]),assoflag=parse(Int,f[6]),
            assenerg=parse(Float64,f[7]),assvol=parse(Float64,f[8]),
            ref=length(f) == 9 ? String(f[9]) : ""))
    end
    for line in eachline(kifile)
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        f = split(s;limit=5)
        length(f) >= 4 || throw(ArgumentError("malformed interaction database row"))
        n1,n2 = String(f[1]),String(f[2])
        key = n1 <= n2 ? (n1,n2) : (n2,n1)
        key in pairs && throw(ArgumentError("duplicate interaction pair"))
        push!(pairs,key)
        a,b = parse.(Float64,f[3:4])
        all(isfinite,(a,b)) || throw(ArgumentError("invalid interaction coefficients"))
        push!(interactions,(name1=n1,name2=n2,a=a,b=b,
            ref=length(f) == 5 ? String(f[5]) : ""))
    end
    dataset = get(q,:dataset,"source")
    if dataset == "cordier2021"
        if !("C2H6" in names)
            push!(compounds,(name="C2H6",molmass=0.0300690,numseg=1.6114,
                segdiam=3.5245,segenerg=190.9926,assoflag=0,assenerg=0.0,
                assvol=0.0,ref="Cordier et al. 2021, Table 1 and page 4"))
            for (n,a) in (("N2",0.07),("CH4",0.0))
                push!(interactions,(name1="C2H6",name2=n,a=a,b=0.0,
                    ref="Cordier et al. 2021 page 4"))
            end
        end
    elseif dataset != "source"
        throw(ArgumentError("dataset must be source or cordier2021"))
    end
    (; compdatabase=compounds, compdatabase_interac=interactions, converged=true)
end

function selected(q)
    db = read_database_pcsaft(q)
    names = strip.(String.(q.species))
    isempty(names) && throw(ArgumentError("species must be nonempty"))
    length(unique(names)) == length(names) ||
        throw(ArgumentError("duplicate species; combine their fractions"))
    props = NamedTuple[]
    for name in names
        i = findfirst(p -> p.name == name,db.compdatabase)
        i === nothing && throw(ArgumentError("species $name absent from selected database"))
        push!(props,db.compdatabase[i])
    end
    (; names,props,db)
end

function extract_species_prop(q::NamedTuple)
    z = selected(q)
    # Retain the source's undefined-composition sentinel, but supply the
    # association metadata that is actually present in the database.
    props = [merge(p,(x=-99.0,)) for p in z.props]
    (; species_prop=props, converged=true)
end

function matrices(z,T)
    n = length(z.names)
    k = zeros(n,n)
    slope = zeros(n,n)
    for i in 1:n, j in i+1:n
        row = findfirst(z.db.compdatabase_interac) do r
            (r.name1 == z.names[i] && r.name2 == z.names[j]) ||
            (r.name2 == z.names[i] && r.name1 == z.names[j])
        end
        row === nothing && throw(ArgumentError("missing interaction for $(z.names[i]), $(z.names[j])"))
        r = z.db.compdatabase_interac[row]
        k[i,j] = k[j,i] = r.a + 1e-4*r.b*T
        slope[i,j] = slope[j,i] = 1e-4*r.b
    end
    k,slope
end

function interaction_parameters(q::NamedTuple)
    z = selected(q)
    T = positive(q.T_K,"T_K")
    k,s = matrices(z,T)
    (; k_ij=k, dk_ij_dT=s, converged=true)
end

function source_inputs(q,T)
    z = selected(q)
    any(p -> p.assoflag != 0,z.props) &&
        throw(ArgumentError("association terms are unsupported"))
    x = composition(q.x,length(z.props))
    m = [p.numseg for p in z.props]
    sigma = [p.segdiam for p in z.props]
    epsilon = [p.segenerg for p in z.props]
    mass = [1000p.molmass for p in z.props]
    k,slope = matrices(z,T)
    p = parameters(T,x,m,sigma,epsilon,k;mass)
    (; p,mass,slope,names=z.names,z)
end

function source_phase(q)
    phase = String(get(q,:phase,"liquid"))
    phase in ("liquid","vapor") || throw(ArgumentError("source phase must be liquid or vapor"))
    phase
end

function native(s)
    merge(s,(rho=s.rho_kg_m3,P=s.P_Pa,Psaft=s.P_Pa,T=s.T_K,
             ln_phi_k=s.lnphi,ln_phi=s.lnphi,ares=s.Ares_J_mol,
             a_res=s.Ares_J_mol,hressRT=s.Hres_J_mol/(R*s.T_K)))
end

function pcsaft_PT(q::NamedTuple)
    phase = source_phase(q)
    T = positive(q.T_K,"T_K")
    P = positive(q.P_Pa,"P_Pa")
    z = source_inputs(q,T)
    native(state_impl(z.p,P,z.mass,phase;kslope=z.slope))
end

function pcsaft_rhoT(q::NamedTuple)
    source_phase(q)
    T = positive(q.T_K,"T_K")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")
    z = source_inputs(q,T)
    r = rho/(sum(z.p.x .* z.mass)/1000)
    native(thermo(T,r,z.p.x,z.p.m,z.p.sigma,z.p.epsilon,z.mass,z.p.kij;kslope=z.slope))
end

P_pcsaft_rho(q::NamedTuple) = pcsaft_rhoT(q)

function P_pcsaft_eta(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    eta = positive(q.eta,"eta")
    eta < ETA_MAX || throw(ArgumentError("eta exceeds supported packing fraction"))
    z = source_inputs(q,T)
    c = context(T,z.p.x,z.p.m,z.p.sigma,z.p.epsilon,z.p.kij)
    rho = eta/c.ceta
    native(thermo(T,rho,z.p.x,z.p.m,z.p.sigma,z.p.epsilon,z.mass,z.p.kij;kslope=z.slope))
end

function pcsaft_Prho(q::NamedTuple)
    source_phase(q)
    P = positive(q.P_Pa,"P_Pa")
    massrho = positive(q.rho_kg_m3,"rho_kg_m3")
    guess = positive(get(q,:T_guess_K,273.0),"T_guess_K")
    z = source_inputs(q,guess)
    rho = massrho/(sum(z.p.x .* z.mass)/1000)
    function value(T)
        k,_ = matrices(z.z,T)
        c = context(T,z.p.x,z.p.m,z.p.sigma,z.p.epsilon,k)
        eta = rho*c.ceta
        0 < eta < ETA_MAX || return NaN
        peta(eta,c)-P
    end
    grid = sort!(unique!(vcat(exp.(range(log(1e-3),log(1e7),length=601)),guess)))
    candidates = Float64[]
    for i in 1:length(grid)-1
        lo,hi = grid[i],grid[i+1]
        fl,fh = value(lo),value(hi)
        isfinite(fl) && isfinite(fh) || continue
        if fl == 0 || fh == 0 || signbit(fl) != signbit(fh)
            t = fl == 0 ? lo : (fh == 0 ? hi : bisect(value,lo,hi))
            abs(value(t)) <= 2e-8*max(P,1) && push!(candidates,t)
        end
    end
    isempty(candidates) &&
        return native(state_failure(guess,P,length(z.p.x),"no temperature root in 0.001 to 1e7 K"))
    T = candidates[argmin(abs.(log.(candidates ./ guess)))]
    zz = source_inputs(q,T)
    s = thermo(T,rho,zz.p.x,zz.p.m,zz.p.sigma,zz.p.epsilon,zz.mass,zz.p.kij;kslope=zz.slope)
    native(merge(s,(temperature_roots_found=length(candidates),)))
end

function alphaV(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    s = pcsaft_PT(q)
    sm = pcsaft_PT(merge(q,(T_K=T*(1-1e-4),)))
    sp = pcsaft_PT(merge(q,(T_K=T*(1+1e-4),)))
    ok = s.converged && sm.converged && sp.converged
    val = ok ? -(sp.rho-sm.rho)/(2e-4*T*s.rho) : NaN
    (; alpha_V=val, converged=ok && isfinite(val),
       message=ok ? "central difference at fixed pressure" : "density solve failed")
end

function cpcv_ssound(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    s = pcsaft_PT(q)
    s.converged || return (rho=NaN,Cp=NaN,Cv=NaN,ssound=NaN,
                           converged=false,message=s.message)
    z = source_inputs(q,T)
    # Preserve every active source ideal-gas correlation, including empirical
    # cryogenic adjustments; no ideal-gas replacement is silently introduced.
    cp0 = sum(z.p.x[i]*ideal_cp(z.names[i],T) for i in eachindex(z.names))
    rho = s.rho_mol_m3
    dt = 1e-3*T
    dr = 1e-3*rho
    function f(t,r)
        k,_ = matrices(z.z,t)
        c = context(t,z.p.x,z.p.m,z.p.sigma,z.p.epsilon,k)
        packing_check(r,c)
        a = core_rho(r,c)
        (A=R*t*a.a,P=R*t*r*a.Z)
    end
    center = f(T,rho)
    tm,tp = f(T-dt,rho),f(T+dt,rho)
    rm,rp = f(T,rho-dr),f(T,rho+dr)
    ATT = (tp.A-2center.A+tm.A)/dt^2
    Pr = (rp.P-rm.P)/(2dr)
    PT = (tp.P-tm.P)/(2dt)
    Cv = cp0-R-T*ATT
    k_T = inv(rho*Pr)
    alpha = k_T*PT
    M = sum(z.p.x .* z.mass)/1000
    # Source used the unweighted mean mass for this one conversion.
    # It is available explicitly for numerical reproduction.
    legacy = get(q,:source_mass_average,false)
    Mused = legacy ? sum(z.mass)/length(z.mass)/1000 : M
    Cp = Cv + T*alpha^2/(k_T*s.rho)*Mused
    w2 = Cp/Cv/k_T/s.rho
    ok = all(isfinite,(Cv,Cp,k_T,w2)) && k_T > 0 && Cv > 0 && Cp > 0 && w2 > 0
    (; rho=s.rho,Cp,Cv,ssound=ok ? sqrt(w2) : NaN,
       Cp0_idealgas=cp0,k_T,alpha,converged=ok,
       message=ok ? "source finite differences; inspect Cp0 correlation scope" :
                    "nonpositive caloric/stability quantity; source Cp0 may be outside its useful range")
end

function univ_cst(q::NamedTuple)
    (; a=permutedims(AC),b=permutedims(BC),converged=true)
end

function resol_sys2x2(q::NamedTuple)
    A = Float64.(q.A)
    B = Float64.(q.B)
    size(A) == (2,2) && length(B) == 2 || throw(ArgumentError("expected 2x2 A and length-2 B"))
    all(isfinite,A) && all(isfinite,B) || throw(ArgumentError("nonfinite linear system"))
    X = lin2(A,B)
    (; X=X === nothing ? fill(NaN,2) : X, converged=X !== nothing)
end

function source_bubble(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    z = source_inputs(q,T)
    bubble_impl(z.p,z.mass;P_guess=get(q,:P_guess_Pa,nothing),
                y_guess=get(q,:y_guess,nothing))
end

function binary_N2CH4_demo(q::NamedTuple)
    T = positive(get(q,:T_K,110.0),"T_K")
    n = Int(get(q,:N_N2,3000))
    n >= 2 || throw(ArgumentError("N_N2 must be at least two"))
    lo,hi = Float64(get(q,:x_N2_1,0.0001)),Float64(get(q,:x_N2_2,0.999))
    0 <= lo < hi <= 1 || throw(ArgumentError("invalid composition interval"))
    # The original loop writes N_N2-1 points, excluding the last endpoint.
    xx = collect(range(lo,hi,length=n))[1:end-1]
    liquid = Vector{Vector{Float64}}()
    vapor = Vector{Vector{Float64}}()
    pressures = Float64[]
    Pguess = Float64(get(q,:P_guess_Pa,100.0))
    yguess = Float64(get(q,:y_guess,0.99999))
    for x1 in xx
        z = source_bubble(merge(q,(species=["N2","CH4"],x=[x1,1-x1],T_K=T,
                                  P_guess_Pa=Pguess,y_guess=yguess)))
        if !z.converged
            return (x=liquid,y=vapor,P=pressures,converged=false,
                    completed=length(pressures),message=z.message)
        end
        push!(liquid,[x1,1-x1])
        push!(vapor,z.y_vapor)
        push!(pressures,z.P_Pa)
        Pguess,yguess = z.P_Pa,z.y_vapor[1]
    end
    (; x=liquid,y=vapor,P=pressures,converged=true,completed=length(pressures),
       message="source composition grid completed")
end