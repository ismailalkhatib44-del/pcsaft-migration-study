function native_phase(q)
    phase_name(get(q,:phase,"liquid"); stable=false)
end

function native_fields(r)
    merge(r, (rho=r.rho_kg_m3, rho_MKSA=r.rho_kg_m3, P=r.P_Pa,
              Psaft=r.P_Pa, T=r.T_K, ares=r.Ares_J_mol,
              a_res=r.Ares_J_mol, ln_phi_k=r.lnphi, ln_phi=r.lnphi,
              hressRT=r.Hres_J_mol/(R*r.T_K)))
end

function pcsaft_PT(q::NamedTuple)
    T, P = Float64(q.T_K), Float64(q.P_Pa)
    positive(T,"T_K"); positive(P,"P_Pa")
    ph = native_phase(q)
    model = named_model(q,T)
    r = state(T,P,model.p,ph; dk=model.dk)
    legacy = NaN
    if r.converged
        # Preserve the source optional enthalpy calculation separately.
        # Its derivative follows a constant-P path and differentiates R*T*a.
        dt = T*1e-4
        a1 = state(T-dt,P,model.p,ph)
        a2 = state(T+dt,P,model.p,ph)
        if a1.converged && a2.converged
            legacy = -(a2.Ares_J_mol-a1.Ares_J_mol)/(2dt*R) + r.Z-1
        end
    end
    merge(native_fields(r), (hressRT_legacy=legacy,))
end

Zandmu_pcsaft_PT(q::NamedTuple) = pcsaft_PT(q)

function pcsaft_rhoT(q::NamedTuple)
    T, rho = Float64(q.T_K), Float64(q.rho_kg_m3)
    positive(T,"T_K"); positive(rho,"rho_kg_m3")
    native_phase(q)
    model = named_model(q,T)
    n = rho/(sum(model.p.x.*model.p.M)/1000)
    validate_density(T,n,model.p)
    native_fields(at_density(T,n,model.p; dk=model.dk))
end

function P_pcsaft_rho(q::NamedTuple)
    r = pcsaft_rhoT(q)
    # The pressure routine is meaningful at negative pressure too; fugacity
    # fields remain unavailable there.
    merge(r, (converged=all(isfinite,(r.Psaft,r.Z,r.ares)),
              fugacity_valid=r.converged))
end

function P_pcsaft_eta(q::NamedTuple)
    T, eta = Float64(q.T_K), Float64(q.eta)
    positive(T,"T_K")
    isfinite(eta) && 0 < eta < ETA_MAX ||
        throw(ArgumentError("eta must be inside (0, $ETA_MAX)"))
    model = named_model(q,T)
    c = kernel(T,model.p)
    n = 6eta/(pi*c.moments[4]*NUMBER_FACTOR)
    r = native_fields(at_density(T,n,model.p; dk=model.dk))
    merge(r, (converged=all(isfinite,(r.Psaft,r.Z,r.ares)),
              fugacity_valid=r.converged))
end

function pcsaft_Prho(q::NamedTuple)
    P, rho = Float64(q.P_Pa), Float64(q.rho_kg_m3)
    positive(P,"P_Pa"); positive(rho,"rho_kg_m3")
    native_phase(q)
    guess = Float64(get(q,:T_guess_K,273.0))
    positive(guess,"T_guess_K")
    bounds = get(q,:T_bounds_K,(0.1,1e5))
    lo,hi = Float64(bounds[1]),Float64(bounds[2])
    positive(lo,"lower temperature bound"); positive(hi,"upper temperature bound")
    lo < hi || throw(ArgumentError("temperature bounds are reversed"))
    model = named_model(q,guess)
    p0 = model.p
    n = rho/(sum(p0.x.*p0.M)/1000)
    pt(T) = merge(p0,(k=p0.k .+ (T-guess).*model.dk,))
    function f(T)
        p = pt(T)
        c = kernel(T,p)
        eta = pi/6*NUMBER_FACTOR*n*c.moments[4]
        0 < eta < ETA_MAX || return NaN
        n*R*T*eos_eta(c,eta).Z-P
    end
    grid = exp.(range(log(lo),log(hi);length=300))
    roots = Float64[]
    lastT,lastf = grid[1],f(grid[1])
    for T in grid[2:end]
        ff = f(T)
        if isfinite(ff) && isfinite(lastf)
            if ff == 0
                push!(roots,T)
            elseif signbit(ff) != signbit(lastf)
                rr = bisect(f,lastT,T;ftol=max(1e-7,P*1e-10))
                rr.converged && push!(roots,rr.root)
            end
        end
        lastT,lastf = T,ff
    end
    isempty(roots) && return native_fields(failed_state(length(p0.x),
        "no temperature root within T_bounds_K"))
    T = roots[argmin(abs.(log.(roots./guess)))]
    r = at_density(T,n,pt(T);dk=model.dk)
    merge(native_fields(r),(temperature_root_count=length(roots),
                            pressure_residual_Pa=r.P_Pa-P))
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    T, P = Float64(q.T_K), Float64(q.P_Pa)
    positive(T,"T_K"); positive(P,"P_Pa")
    ph = native_phase(q)
    model = named_model(q,T)
    r = state(T,P,model.p,ph)
    dt = 1e-4*T
    p1 = merge(model.p,(k=model.p.k .- dt.*model.dk,))
    p2 = merge(model.p,(k=model.p.k .+ dt.*model.dk,))
    r1,r2 = state(T-dt,P,p1,ph),state(T+dt,P,p2,ph)
    ok = r.converged && r1.converged && r2.converged
    alpha = ok ? -(r2.rho_kg_m3-r1.rho_kg_m3)/(2dt*r.rho_kg_m3) : NaN
    (converged=ok && isfinite(alpha), alpha_V=alpha, rho=r.rho_kg_m3,
     message=ok ? "centered constant-pressure derivative" : "density solve failed")
end

function cpcv_ssound(q::NamedTuple)
    T,P = Float64(q.T_K),Float64(q.P_Pa)
    positive(T,"T_K"); positive(P,"P_Pa")
    ph = native_phase(q)
    model = named_model(q,T)
    p = model.p
    cp0 = sum(p.x[i]*cp0_value(model.species[i],T) for i in eachindex(p.x))
    r = state(T,P,p,ph)
    if !r.converged
        return (converged=false,rho=NaN,Cp=NaN,Cv=NaN,ssound=NaN,
                Cp_corrected=NaN,ssound_corrected=NaN,message=r.message)
    end
    n, rho = r.rho_mol_m3, r.rho_kg_m3
    dt, dn = T*1e-3,n*1e-3
    p1 = merge(p,(k=p.k .- dt.*model.dk,))
    p2 = merge(p,(k=p.k .+ dt.*model.dk,))
    for (tt,nn,pp) in ((T-dt,n,p1),(T+dt,n,p2),(T,n-dn,p),(T,n+dn,p))
        validate_density(tt,nn,pp)
    end
    z1,z2 = eos(T-dt,n,p1),eos(T+dt,n,p2)
    aTT = (R*(T+dt)*z2.a - 2r.Ares_J_mol + R*(T-dt)*z1.a)/dt^2
    dPdn = ((n+dn)*R*T*eos(T,n+dn,p).Z -
            (n-dn)*R*T*eos(T,n-dn,p).Z)/(2dn)
    dPdT = (n*R*(T+dt)*z2.Z - n*R*(T-dt)*z1.Z)/(2dt)
    kT = inv(n*dPdn)
    alpha = kT*dPdT
    Cv = cp0-R-T*aTT
    # Source arithmetic average retained under the native output spelling.
    Msource = sum(p.M)/length(p.M)/1000
    Mphysical = sum(p.x.*p.M)/1000
    Cp = Cv + T*alpha^2/kT/rho*Msource
    Cpcorrected = Cv + T*alpha^2/kT/rho*Mphysical
    sound2 = Cp/Cv/kT/rho
    corrected2 = Cpcorrected/Cv/kT/rho
    ok = all(isfinite,(Cp,Cv,kT,sound2,corrected2)) &&
         kT > 0 && Cv > 0 && Cp > 0 && sound2 > 0
    (converged=ok, rho=rho, Cp=Cp, Cv=Cv,
     ssound=ok ? sqrt(sound2) : NaN, Cp_corrected=Cpcorrected,
     ssound_corrected=corrected2>0 && Cv>0 && kT>0 ? sqrt(corrected2) : NaN,
     Cp0_idealgas=cp0, k_T=kT, alpha=alpha,
     message=ok ? "source finite differences and source Cp mass average" :
                  "unstable state or nonpositive caloric/acoustic quantity")
end

function binary_equilibrium(q::NamedTuple)
    T = Float64(q.T_K)
    model = named_model(q,T)
    p = model.p
    r = bubble_point(T,p.x,p.m,p.s,p.e,p.M,p.k;
                    initial_P=get(q,:P_Pa,nothing),
                    initial_y=get(q,:y,nothing),
                    maxiter=Int(get(q,:maxiter,70)))
    merge(r,(P=r.P_Pa,y=r.y_vapor,x=copy(p.x)))
end

function binary_N2CH4_demo(q::NamedTuple)
    T = Float64(get(q,:T_K,110.0))
    N = Int(get(q,:N_N2,3000))
    N >= 2 || throw(ArgumentError("N_N2 must be at least two"))
    firstx,lastx = Float64(get(q,:x_N2_1,0.0001)),Float64(get(q,:x_N2_2,0.999))
    0 < firstx < lastx < 1 || throw(ArgumentError("invalid composition interval"))
    rows = NamedTuple[]
    Pguess = Float64(get(q,:P_Pa,100.0))
    yguess = [0.99999,0.00001]
    # Preserve source's N_N2-1 evaluations; its final grid endpoint is excluded.
    for i in 0:N-2
        x1 = firstx+i*(lastx-firstx)/(N-1)
        input = merge(q,(species=["N2","CH4"],x=[x1,1-x1],T_K=T,
                         P_Pa=Pguess,y=yguess))
        r = binary_equilibrium(input)
        r.converged || return (converged=false,rows=rows,
            failed_index=i+1,message=r.message)
        push!(rows,(xN2=x1,yN2=r.y[1],P=r.P,P_bar=r.P/1e5))
        Pguess,yguess = r.P,r.y
    end
    (converged=true,rows=rows,failed_index=0,message="diagram complete")
end

function pcsaft_demo(q::NamedTuple)
    base = merge(q,(species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=1.5e5))
    vapor = pcsaft_PT(merge(base,(phase="vapor",)))
    liquid = pcsaft_PT(merge(base,(phase="liquid",)))
    inverse = liquid.converged ?
        pcsaft_Prho(merge(base,(phase="liquid",rho_kg_m3=liquid.rho))) :
        native_fields(failed_state(2,"liquid example failed"))
    if get(q,:dataset,"source") == "cordier2021"
        ternary = pcsaft_PT(merge(base,(species=["N2","CH4","C2H6"],
                                  x=[0.2,0.2,0.6],phase="liquid")))
        return (converged=vapor.converged && liquid.converged &&
                          inverse.converged && ternary.converged,
                vapor=vapor,liquid=liquid,inverse=inverse,ternary=ternary)
    end
    (converged=vapor.converged && liquid.converged && inverse.converged,
     vapor=vapor,liquid=liquid,inverse=inverse,
     ternary=(converged=false,message="C2H6 absent from source database; select dataset=cordier2021 explicitly"))
end