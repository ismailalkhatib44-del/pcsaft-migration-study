function native_fields(st)
    merge(st, (rho=st.rho_kg_m3, rho_MKSA=st.rho_kg_m3, P=st.P_Pa,
               Psaft=st.P_Pa, T=st.T_K, ares=st.Ares_J_mol,
               a_res=st.Ares_J_mol, ln_phi_k=st.lnphi))
end

function source_phase(q)
    checkphase(get(q, :phase, "liquid"); stable=false)
end

function native_at_density(T, rho_mass, context; require_fugacity=true)
    p = source_model(context, T)
    rho = positive(rho_mass, "rho_kg_m3") / meanmass(p)
    checkdensity(T, rho, p)
    k = kernel(T, rho, p.x, p)
    if require_fugacity
        return native_fields(properties(T, rho, p))
    end
    # The lower-level source pressure kernel is defined even for negative pressure.
    ax = zeros(length(p.x))
    for i in eachindex(ax)
        xx = ComplexF64.(p.x)
        xx[i] += CS_STEP*im
        ax[i] = imag(kernel(T, rho, xx, p).a)/CS_STEP
    end
    mu = k.a + k.Z - 1 .+ ax .- sum(p.x .* ax)
    P = rho*R*T*k.Z
    (converged=all(isfinite, (P,k.Z,k.a)) && all(isfinite,mu),
     Psaft=P, P=P, Z=k.Z, muskT_k=mu, ares=R*T*k.a,
     a_res=R*T*k.a, rho=rho_mass, rho_MKSA=rho_mass,
     eta=k.eta, T=T)
end

function pcsaft_rhoT(q::NamedTuple)
    source_phase(q)
    T = positive(q.T_K, "T_K")
    native_at_density(T, q.rho_kg_m3, source_context(q))
end

function P_pcsaft_rho(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    native_at_density(T, q.rho_kg_m3, source_context(q); require_fugacity=false)
end

function P_pcsaft_eta(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    eta = positive(q.eta, "eta")
    eta < ETA_MAX || throw(ArgumentError("eta exceeds closest packing"))
    context = source_context(q)
    p = source_model(context,T)
    rhomass = eta/density_scale(T,p)*meanmass(p)
    native_at_density(T,rhomass,context; require_fugacity=false)
end

function native_PT_base(T,P,context,phase)
    p = source_model(context,T)
    rho,nr = select_density(T,P,p,phase)
    st = native_fields(properties(T,rho,p))
    merge(st,(root_count=nr, pressure_residual_Pa=st.P-P))
end

function pcsaft_PT(q::NamedTuple)
    phase = source_phase(q)
    T,P = positive(q.T_K,"T_K"),positive(q.P_Pa,"P_Pa")
    context = source_context(q)
    st = native_PT_base(T,P,context,phase)

    # Preserve the native optional output, including its fixed-P dimensional
    # Helmholtz derivative and frozen kij. Correct thermodynamic H is separate.
    p = source_model(context,T)
    dt = 1e-4*T
    r1,_ = select_density(T-dt,P,p,phase)
    r2,_ = select_density(T+dt,P,p,phase)
    a1 = R*(T-dt)*kernel(T-dt,r1,p.x,p).a
    a2 = R*(T+dt)*kernel(T+dt,r2,p.x,p).a
    legacyh = -(a2-a1)/(2dt*R)+st.Z-1

    # Named database interactions can vary with T. Include that dependence in
    # the additional corrected enthalpy/entropy using a fixed-density stencil.
    rho = st.rho_mol_m3
    hstep = 1e-4*T
    ared(temp) = kernel(temp,rho,context.x,source_model(context,temp)).a
    at = (ared(T-2hstep)-8ared(T-hstep)+8ared(T+hstep)-ared(T+2hstep))/(12hstep)
    hcorr = -T*at+st.Z-1
    scorr = -T*at-st.a_reduced
    merge(st,(hressRT=legacyh, Hres_J_mol=R*T*hcorr,
              Sres_J_mol_K=R*scorr,
              Sres_PT_J_mol_K=R*(scorr+log(st.Z)),
              hressRT_corrected=hcorr,
              message="converged; hressRT preserves the source optional-output convention"))
end

Zandmu_pcsaft_PT(q::NamedTuple) = begin
    phase = source_phase(q)
    native_PT_base(positive(q.T_K,"T_K"),positive(q.P_Pa,"P_Pa"),
                   source_context(q),phase)
end

function pcsaft_Prho(q::NamedTuple)
    source_phase(q)
    P,rhomass = positive(q.P_Pa,"P_Pa"),positive(q.rho_kg_m3,"rho_kg_m3")
    context = source_context(q)
    function f(T)
        p = source_model(context,T)
        rho = rhomass/meanmass(p)
        eta = rho*density_scale(T,p)
        0 < eta < ETA_MAX || return NaN
        pressure_value(T,rho,p)-P
    end
    grid = sort!(unique!(vcat(exp.(range(log(0.01),log(1e5),length=700)),[273.0])))
    roots = Float64[]
    a,fa = grid[1],f(grid[1])
    for b in grid[2:end]
        fb = f(b)
        if isfinite(fa) && isfinite(fb)
            if fa == 0
                push!(roots,a)
            elseif fb == 0
                push!(roots,b)
            elseif signbit(fa) != signbit(fb)
                push!(roots,bisect_root(f,a,b;ftol=max(1e-7,P*2e-11)))
            end
        end
        a,fa = b,fb
    end
    isempty(roots) && throw(ConvergenceError("no temperature root resolved in 0.01 to 100000 K"))
    T = roots[argmin(abs.(log.(roots ./ 273.0)))]
    st = native_at_density(T,rhomass,context)
    merge(st,(temperature_root_count=length(roots),pressure_residual_Pa=st.P-P,
              message="converged; temperature-dependent kij updated during inversion"))
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    phase = source_phase(q)
    T,P = positive(q.T_K,"T_K"),positive(q.P_Pa,"P_Pa")
    context = source_context(q)
    st = native_PT_base(T,P,context,phase)
    dt = 1e-4*T
    a = native_PT_base(T-dt,P,context,phase)
    b = native_PT_base(T+dt,P,context,phase)
    value = -(b.rho-a.rho)/(2dt*st.rho)
    isfinite(value) || throw(ConvergenceError("nonfinite thermal expansion"))
    (converged=true,alpha_V=value,rho=st.rho)
end

function cpcv_ssound(q::NamedTuple)
    phase = source_phase(q)
    T,P = positive(q.T_K,"T_K"),positive(q.P_Pa,"P_Pa")
    context = source_context(q)
    st = native_PT_base(T,P,context,phase)
    rho = st.rho
    pd = 1e-3
    function at(temp,rhomass)
        p = source_model(context,temp)
        rm = rhomass/meanmass(p)
        checkdensity(temp,rm,p)
        k = kernel(temp,rm,p.x,p)
        (a=R*temp*k.a,P=rm*R*temp*k.Z)
    end
    center = at(T,rho)
    tm,tp = at(T*(1-pd),rho),at(T*(1+pd),rho)
    rm,rp = at(T,rho*(1-pd)),at(T,rho*(1+pd))
    aTT = (tp.a-2center.a+tm.a)/(T*pd)^2
    Prho = (rp.P-rm.P)/(2rho*pd)
    PT = (tp.P-tm.P)/(2T*pd)
    Prho > 0 || throw(ConvergenceError("nonpositive isothermal stiffness"))
    k_T = 1/(rho*Prho)
    alpha = k_T*PT
    Cp0 = sum(context.x[i]*cp0(context.rows[i].name,T) for i in eachindex(context.x))
    Cv = Cp0-R-T*aTT
    # Native arithmetic molecular-mass average retained by default.
    corrected = get(q,:correct_molar_mass,false)
    mass = corrected ? sum(context.x[i]*context.rows[i].molmass for i in eachindex(context.x)) :
                       sum(r.molmass for r in context.rows)/length(context.rows)
    Cp = Cv+T*alpha^2/k_T/rho*mass
    w2 = Cp/Cv/k_T/rho
    isfinite(w2) && w2 > 0 && Cv > 0 && Cp > 0 ||
        throw(ConvergenceError("source Cp0 correlation gives nonphysical caloric/acoustic state"))
    (converged=true,rho=rho,Cp=Cp,Cv=Cv,ssound=sqrt(w2),
     k_T=k_T,alpha=alpha,Cp0_idealgas=Cp0,
     molmass_average=mass,correct_molar_mass=corrected)
end

function resol_sys2x2(q::NamedTuple)
    size(q.A) == (2,2) && length(q.B) == 2 ||
        throw(ArgumentError("A must be 2 by 2 and B length 2"))
    all(isfinite,q.A) && all(isfinite,q.B) || throw(ArgumentError("nonfinite linear system"))
    a,b = q.A,q.B
    det = a[1,1]*a[2,2]-a[2,1]*a[1,2]
    det != 0 || throw(ConvergenceError("singular 2 by 2 system"))
    X = [(b[1]*a[2,2]-b[2]*a[1,2])/det,
         (a[1,1]*b[2]-a[2,1]*b[1])/det]
    (converged=all(isfinite,X),X=X,det=det)
end

function pcsaft_demo(q::NamedTuple)
    base = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=150000.0)
    dbopt = haskey(q,:database_dir) ? (database_dir=q.database_dir,) : NamedTuple()
    vapor = Zandmu_pcsaft_PT(merge(base,dbopt,(phase="vapor",)))
    liquid = Zandmu_pcsaft_PT(merge(base,dbopt,(phase="liquid",)))
    inverse = pcsaft_Prho(merge(base,dbopt,(phase="liquid",rho_kg_m3=liquid.rho)))
    (converged=true,vapor=vapor,liquid=liquid,T_Prho=inverse.T,
     ternary_status="not run: frozen source database has no C2H6 row or its pairs")
end

function binary_N2CH4_demo(q::NamedTuple)
    T = positive(get(q,:T_K,110.0),"T_K")
    names = get(q,:species,["N2","CH4"])
    length(names) == 2 || throw(ArgumentError("binary demo needs two species"))
    N = Int(get(q,:N_N2,3000))
    N >= 2 || throw(ArgumentError("N_N2 must be >= 2"))
    xmin,xmax = Float64(get(q,:x_N2_1,0.0001)),Float64(get(q,:x_N2_2,0.999))
    0 < xmin < xmax < 1 || throw(ArgumentError("need 0 < x_N2_1 < x_N2_2 < 1"))
    dbopt = haskey(q,:database_dir) ? (database_dir=q.database_dir,) : NamedTuple()
    rows = NamedTuple[]
    initial = nothing
    for i in 1:N-1
        x1 = xmin+(i-1)*(xmax-xmin)/(N-1)
        query = merge((species=names,x=[x1,1-x1]),dbopt)
        context = source_context(query)
        p = source_model(context,T)
        st = try
            bubble_solve(T,p;initial=initial)
        catch err
            err isa ConvergenceError || rethrow()
            return (converged=false,points=rows,P=[v.P for v in rows],
                    x=[v.x for v in rows],y=[v.y for v in rows],
                    failed_index=i,message=err.message)
        end
        push!(rows,(x=x1,y=st.y_vapor[1],P=st.P_Pa,
                    rho_liquid_mol_m3=st.rho_liquid_mol_m3,
                    rho_vapor_mol_m3=st.rho_vapor_mol_m3))
        initial = (st.P_Pa,st.y_vapor[1])
    end
    (converged=true,points=rows,P=[v.P for v in rows],
     x=[v.x for v in rows],y=[v.y for v in rows],
     failed_index=0,message="converged")
end