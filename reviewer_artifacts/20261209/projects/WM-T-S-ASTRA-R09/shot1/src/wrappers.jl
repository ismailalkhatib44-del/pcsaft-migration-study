function source_phase(q)
    s = String(get(q, :phase, "liquid"))
    s in ("liquid", "vapor") || throw(ArgumentError("source phase must be liquid or vapor"))
    s
end

function native_fields(s)
    merge(s, (rho=s.rho_kg_m3, T=s.T_K, P=s.P_Pa, Psaft=s.P_Pa,
              ares=s.Ares_J_mol, a_res=s.Ares_J_mol, ln_phi_k=s.lnphi))
end

function named_PT_base(q)
    T, P = positive(q.T_K, "T_K"), positive(q.P_Pa, "P_Pa")
    a = named_model(q, T)
    state_at(T, P, a, source_phase(q)), a
end

# Reproduces the source's optional enthalpy calculation: finite difference of
# dimensional Ares along a constant-P branch, holding kij at its base-T value.
# This is intentionally separate from the correct fixed-density derivative.
function legacy_h(s, a, phase)
    s.converged || return NaN
    h = s.T_K * 1.0e-4
    lo = state_at(s.T_K-h, s.P_Pa, a, phase)
    hi = state_at(s.T_K+h, s.P_Pa, a, phase)
    lo.converged && hi.converged || return NaN
    -(hi.Ares_J_mol-lo.Ares_J_mol)/(2h*R) + s.Z - 1
end

function source_enthalpy(q::NamedTuple)
    s, a = named_PT_base(q)
    h = legacy_h(s, a, source_phase(q))
    (converged=s.converged && isfinite(h), hressRT=h,
     hressRT_corrected=s.Hres_J_mol/(R*s.T_K))
end

function pcsaft_PT(q::NamedTuple)
    s, a = named_PT_base(q)
    h = legacy_h(s, a, source_phase(q))
    merge(native_fields(s), (hressRT=h, hressRT_corrected=s.Hres_J_mol/(R*s.T_K),
                            enthalpy_source_converged=isfinite(h)))
end

function pcsaft_rhoT(q::NamedTuple)
    source_phase(q)
    T = positive(q.T_K, "T_K")
    a = named_model(q, T)
    rho = positive(q.rho_kg_m3, "rho_kg_m3") / meanmass(a)
    check_density(T, rho, a)
    s = thermo_at(T, rho, a)
    ok = s.Z > 0 && all(isfinite, s.lnphi)
    native_fields(merge(s, (converged=ok, root_count=0,
        message=ok ? "ok" : "Nonpositive Z: fugacity logarithm is undefined")))
end

function P_pcsaft_rho(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    a = named_model(q, T)
    rho = positive(q.rho_kg_m3, "rho_kg_m3") / meanmass(a)
    check_density(T, rho, a)
    s = thermo_at(T, rho, a)
    native_fields(merge(s, (converged=isfinite(s.P_Pa) && isfinite(s.Ares_J_mol),
                           root_count=0, message="Fixed-density EOS; phase stability not required")))
end

function P_pcsaft_eta(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    a = named_model(q, T)
    eta = positive(q.eta, "eta")
    eta < MAXETA || throw(ArgumentError("eta exceeds close packing"))
    s = thermo_at(T, eta/volume_factor(T,a), a)
    native_fields(merge(s, (converged=isfinite(s.P_Pa) && isfinite(s.Ares_J_mol),
                           root_count=0, message="Fixed-packing-fraction EOS")))
end

function Zandmu_pcsaft_PT(q::NamedTuple)
    s, _ = named_PT_base(q)
    native_fields(s)
end

function pcsaft_Prho(q::NamedTuple)
    source_phase(q)
    P = positive(q.P_Pa, "P_Pa")
    massrho = positive(q.rho_kg_m3, "rho_kg_m3")
    # Validate names and interactions before entering the numerical search.
    a0 = named_model(q, 273.0)
    rho = massrho / meanmass(a0)
    function f(T)
        a = named_model(q, T) # kij(T) must be evaluated at each trial T.
        eta = rho * volume_factor(T, a)
        eta < MAXETA || return NaN
        pressure_at(T, rho, a).P - P
    end
    tmin = positive(get(q, :Tmin_K, 0.1), "Tmin_K")
    tmax = positive(get(q, :Tmax_K, 1.0e6), "Tmax_K")
    tmax > tmin || throw(ArgumentError("Tmax_K must exceed Tmin_K"))
    grid = exp.(range(log(tmin), log(tmax), length=420))
    roots = Float64[]
    for i in 1:length(grid)-1
        fl, fh = f(grid[i]), f(grid[i+1])
        if isfinite(fl) && isfinite(fh) && (abs(fl) < P*1e-10 || signbit(fl) != signbit(fh))
            t, ok = bisect(f, grid[i], grid[i+1]; ftol=max(1.0e-6,P*1.0e-10))
            ok && push!(roots,t)
        end
    end
    if isempty(roots)
        return native_fields(failed_state(length(a0.x),NaN,P,"No temperature root in the requested search interval"))
    end
    guess = positive(get(q,:T_guess_K,273.0),"T_guess_K")
    T = roots[argmin(abs.(log.(roots ./ guess)))]
    a = named_model(q,T)
    s = thermo_at(T,rho,a)
    native_fields(merge(s,(converged=s.Z>0 && all(isfinite,s.lnphi),
                          root_count=length(roots),message="ok")))
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    s, _ = named_PT_base(q)
    if !s.converged
        return (converged=false, alpha_V=NaN)
    end
    h = s.T_K * 1.0e-4
    lo, _ = named_PT_base(merge(q,(T_K=s.T_K-h,)))
    hi, _ = named_PT_base(merge(q,(T_K=s.T_K+h,)))
    ok = lo.converged && hi.converged
    (converged=ok, alpha_V=ok ? -(hi.rho_kg_m3-lo.rho_kg_m3)/(2h*s.rho_kg_m3) : NaN)
end

function cpcv_ssound(q::NamedTuple)
    s, a = named_PT_base(q)
    if !s.converged
        return (converged=false, rho=NaN, Cp=NaN, Cv=NaN, ssound=NaN,
                Cp_corrected=NaN, ssound_corrected=NaN)
    end
    T, rho = s.T_K, s.rho_mol_m3
    hT, hr = T*1.0e-3, rho*1.0e-3
    am, ap = named_model(q,T-hT), named_model(q,T+hT)
    vm, vp = pressure_at(T-hT,rho,am), pressure_at(T+hT,rho,ap)
    aTT = (R*(T+hT)*vp.a - 2*s.Ares_J_mol + R*(T-hT)*vm.a)/hT^2
    pm, pp = pressure_at(T,rho-hr,a).P, pressure_at(T,rho+hr,a).P
    dPdr = (pp-pm)/(2hr)
    dPdT = (vp.P-vm.P)/(2hT)
    kt = 1/(rho*dPdr)
    alpha = kt*dPdT
    cp0 = sum(a.x[i]*cp0_value(q.species[i],T) for i in eachindex(a.x))
    cv = cp0 - R - T*aTT
    # Preserve the arithmetic molar-mass average in the native source output.
    arithmetic_mass = sum(a.mass)/length(a.mass)/1000
    cp = cv + T*alpha^2/kt/s.rho_kg_m3*arithmetic_mass
    cp_corrected = cv + T*alpha^2/kt/s.rho_kg_m3*meanmass(a)
    w2 = cp/cv/kt/s.rho_kg_m3
    w2_corrected = cp_corrected/cv/kt/s.rho_kg_m3
    ok = all(isfinite,(cp,cv,kt,w2)) && cv>0 && cp>0 && kt>0 && w2>0
    (converged=ok, rho=s.rho_kg_m3, Cp=cp, Cv=cv,
     ssound=ok ? sqrt(w2) : NaN, Cp_corrected=cp_corrected,
     ssound_corrected=w2_corrected>0 && cv>0 && kt>0 ? sqrt(w2_corrected) : NaN,
     Cp0_idealgas=cp0, k_T=kt, alpha=alpha,
     message=ok ? "ok; native Cp uses source arithmetic mean mass" :
                  "Nonphysical caloric response from source correlations or unstable state")
end

function pcsaft_demo(q::NamedTuple)
    states = NamedTuple[]
    for phase in ("vapor","liquid")
        s, _ = named_PT_base((species=["N2","CH4"],x=[0.2,0.8],
                              phase=phase,T_K=90.0,P_Pa=150000.0))
        push!(states,s)
    end
    third = (converged=false, message="Original ternary example needs C2H6 and two interaction rows absent from the source database slice")
    (converged=all(s->s.converged,states), states=states, ternary_example=third)
end

function binary_N2CH4_demo(q::NamedTuple)
    species = get(q,:species,["N2","CH4"])
    length(species)==2 || throw(ArgumentError("binary diagram requires two species"))
    T = positive(get(q,:T_K,110.0),"T_K")
    # Supplying x requests one bubble point, allowing deterministic wrapper use.
    if haskey(q,:x)
        a = named_model(merge(q,(species=species,)),T)
        ans = bubble_model(T,a)
        return merge(ans,(P=ans.P_Pa, x=copy(a.x), y=ans.y_vapor,
                          P_bar=ans.P_Pa/1.0e5))
    end
    N = Int(get(q,:N_N2,3000))
    N >= 2 || throw(ArgumentError("N_N2 must be at least two"))
    xlo, xhi = Float64(get(q,:x_N2_1,0.0001)), Float64(get(q,:x_N2_2,0.999))
    0 < xlo < xhi < 1 || throw(ArgumentError("invalid composition range"))
    points = NamedTuple[]
    previous = nothing
    for x1 in range(xlo,xhi,length=N)[1:end-1]
        qq = merge(q,(species=species,x=[x1,1-x1]))
        a = named_model(qq,T)
        ans = bubble_model(T,a;initial=previous)
        push!(points,merge(ans,(x=copy(a.x),y=ans.y_vapor,P=ans.P_Pa,P_bar=ans.P_Pa/1e5)))
        ans.converged || break
        b = with_x(a,ans.y_vapor)
        previous = [log(ans.rho_liquid_mol_m3*volume_factor(T,a)),
                    log(ans.rho_vapor_mol_m3*volume_factor(T,b)),
                    log(ans.y_vapor[1]/ans.y_vapor[2])]
    end
    if haskey(q,:output_dir)
        dir = String(q.output_dir)
        mkpath(dir)
        open(joinpath(dir,"binary_diag_N2CH4_L.dat"),"w") do io
            println(io,"# TitanPCSAFT; T = $T K; x(1), P(bar)")
            for p in points
                p.converged && @printf(io,"%15.7e %15.7e\n",p.x[1],p.P_bar)
            end
        end
        open(joinpath(dir,"binary_diag_N2CH4_V.dat"),"w") do io
            println(io,"# TitanPCSAFT; T = $T K; y(1), P(bar)")
            for p in points
                p.converged && @printf(io,"%15.7e %15.7e\n",p.y[1],p.P_bar)
            end
        end
    end
    (converged=length(points)==N-1 && all(p->p.converged,points),
     points=points, x=[p.x[1] for p in points], y=[p.y[1] for p in points],
     P=[p.P for p in points], P_bar=[p.P_bar for p in points])
end