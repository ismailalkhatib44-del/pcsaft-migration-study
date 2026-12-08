function native(s)
    merge(s,(rho=s.rho_kg_m3, rho_MKSA=s.rho_kg_m3,
             P=s.P_Pa, Psaft=s.P_Pa, T=s.T_K,
             muskT_k=s.mu_res_kT,ln_phi_k=s.lnphi,
             ares=s.Ares_J_mol,a_res=s.Ares_J_mol,
             hressRT=s.Hres_J_mol/(R*s.T_K)))
end

function pcsaft_PT(q::NamedTuple)
    v = named_parameters(q)
    T, P = positive(q.T_K,"T_K"), positive(q.P_Pa,"P_Pa")
    ph = phasecheck(q.phase)
    native(state_internal(T,P,v.x,v.m,v.sig,v.e,v.mw,v.ka+T*v.kb,ph;
                          kslope=v.kb))
end

Zandmu_pcsaft_PT(q::NamedTuple) = pcsaft_PT(q)

function pcsaft_rhoT(q::NamedTuple)
    v = named_parameters(q)
    phasecheck(q.phase)
    T, rho = positive(q.T_K,"T_K"), positive(q.rho_kg_m3,"rho_kg_m3")
    c = rho/(sum(v.x.*v.mw)/1000)
    native(at_density(T,c,v.x,v.m,v.sig,v.e,v.mw,v.ka+T*v.kb;kslope=v.kb))
end

function P_pcsaft_rho(q::NamedTuple)
    v = named_parameters(q)
    T, rho = positive(q.T_K,"T_K"), positive(q.rho_kg_m3,"rho_kg_m3")
    c = rho/(sum(v.x.*v.mw)/1000)
    k = v.ka+T*v.kb
    p = evaluate_pressure(T,c,v.x,v.m,v.sig,v.e,k)
    prep = prepare(T,v.x,v.m,v.sig,v.e,k)
    mu = chemical(prep,c,v.m,v.sig,v.e,k).mu
    (converged=p.converged,Psaft=p.P_Pa,Z=p.Z,muskT_k=mu,
     ares=p.Ares_J_mol,eta=p.eta,rho=rho)
end

function P_pcsaft_eta(q::NamedTuple)
    v = named_parameters(q)
    T = positive(q.T_K,"T_K")
    eta = positive(q.eta,"eta")
    eta < ETA_MAX || throw(DomainError(eta,"packing fraction exceeds closest packing"))
    p = prepare(T,v.x,v.m,v.sig,v.e,v.ka+T*v.kb)
    rho = eta/p.ceta*sum(v.x.*v.mw)/1000
    P_pcsaft_rho(merge(q,(rho_kg_m3=rho,)))
end

function pcsaft_Prho(q::NamedTuple)
    v = named_parameters(q)
    phasecheck(q.phase)
    P, rho = positive(q.P_Pa,"P_Pa"),positive(q.rho_kg_m3,"rho_kg_m3")
    c = rho/(sum(v.x.*v.mw)/1000)
    function residual(T)
        p = prepare(T,v.x,v.m,v.sig,v.e,v.ka+T*v.kb)
        eta = c*p.ceta
        if !(0 < eta < ETA_MAX)
            return NaN
        end
        pressure_eta(p,eta)-P
    end
    grid = exp.(collect(range(log(0.1),log(1e5);length=360)))
    roots = Float64[]
    for i in 1:length(grid)-1
        a,b = grid[i],grid[i+1]
        fa,fb = residual(a),residual(b)
        if isfinite(fa) && isfinite(fb) &&
           (fa==0 || fb==0 || signbit(fa)!=signbit(fb))
            r = bisect(residual,a,b;atol=max(1e-6,1e-10*P),rtol=1e-12)
            r.converged && push!(roots,r.root)
        end
    end
    if isempty(roots)
        return native(failure(length(v.x),"temperature root not bracketed on 0.1..100000 K";
                              P=P))
    end
    guess = positive(get(q,:T_guess_K,273.0),"T_guess_K")
    T = roots[argmin(abs.(log.(roots./guess)))]
    s = at_density(T,c,v.x,v.m,v.sig,v.e,v.mw,v.ka+T*v.kb;kslope=v.kb)
    native(merge(s,(pressure_residual_Pa=s.P_Pa-P,nroots=length(roots),
                    converged=s.converged && abs(s.P_Pa-P)<=max(1e-5,2e-8*P))))
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function univ_cst(q::NamedTuple)
    # Native Fortran dimensions: first index 0:2, second index 0:6.
    (converged=true,a=permutedims(UA),b=permutedims(UB))
end

function resol_sys2x2(q::NamedTuple)
    A,B = q.A,q.B
    size(A)==(2,2) && length(B)==2 ||
        throw(ArgumentError("A must be 2 by 2 and B length 2"))
    all(isfinite,A) && all(isfinite,B) ||
        throw(ArgumentError("linear system must be finite"))
    det = A[1,1]*A[2,2]-A[2,1]*A[1,2]
    if det == 0
        return (converged=false,X=fill(NaN,2),det=det,message="singular system")
    end
    X = [(B[1]*A[2,2]-B[2]*A[1,2])/det,
         (A[1,1]*B[2]-A[2,1]*B[1])/det]
    (converged=all(isfinite,X),X=X,det=det,message="ok")
end

function named_bubble(q::NamedTuple)
    v = named_parameters(q)
    length(v.x)==2 || throw(ArgumentError("binary composition required"))
    T = positive(q.T_K,"T_K")
    b = bubble_internal(T,v.x,v.m,v.sig,v.e,v.mw,v.ka+T*v.kb;
                        P0=get(q,:P_guess_Pa,nothing),y0=get(q,:y_guess,nothing))
    merge(b,(P=b.P_Pa,P_bar=b.P_Pa/BAR_PA,x=v.x,y=b.y_vapor))
end

function binary_N2CH4_demo(q::NamedTuple)
    N = Int(get(q,:Npoints,3000))
    N >= 2 || throw(ArgumentError("Npoints must be >= 2"))
    T = positive(get(q,:T_K,110.0),"T_K")
    xmin,xmax = Float64(get(q,:x_min,0.0001)),Float64(get(q,:x_max,0.999))
    0 < xmin < xmax < 1 || throw(ArgumentError("invalid composition interval"))
    rows = NamedTuple[]
    P0,y0 = 100.0,[0.99999,0.00001]
    # Source writes Npoints-1 rows, intentionally not the final endpoint.
    for i in 0:N-2
        xx = xmin+(xmax-xmin)*i/(N-1)
        qi = merge(q,(species=["N2","CH4"],x=[xx,1-xx],T_K=T,
                      P_guess_Pa=P0,y_guess=y0))
        b = named_bubble(qi)
        if !b.converged
            return (converged=false,rows=rows,failed_index=i+1,message=b.message)
        end
        push!(rows,(x_N2=xx,y_N2=b.y[1],P=b.P,P_bar=b.P_bar))
        P0,y0 = b.P,b.y
    end
    (converged=true,rows=rows,failed_index=0,message="ok")
end

function pcsaft_demo(q::NamedTuple)
    base = merge(q,(species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=1.5e5))
    vapor = pcsaft_PT(merge(base,(phase="vapor",)))
    liquid = pcsaft_PT(merge(base,(phase="liquid",)))
    roundtrip = liquid.converged ?
        pcsaft_Prho(merge(base,(phase="liquid",rho_kg_m3=liquid.rho,))) :
        native(failure(2,"liquid calculation failed"))
    # The source slice has no C2H6 row. Enable the third source example only
    # by explicitly choosing the supplied paper's separate parameter set.
    ternary = nothing
    if get(q,:parameter_set,"source") == "titan2021"
        ternary = pcsaft_PT(merge(q,(species=["N2","CH4","C2H6"],
                   x=[0.2,0.2,0.6],T_K=90.0,P_Pa=1.5e5,phase="liquid")))
    end
    (converged=vapor.converged && liquid.converged && roundtrip.converged &&
               (ternary===nothing || ternary.converged),
     vapor=vapor,liquid=liquid,roundtrip=roundtrip,ternary=ternary)
end