include("solid_data.jl")

function intext_linear(q::NamedTuple)
    x, y = Float64.(q.x), Float64.(q.y)
    length(x) == length(y) && length(x) >= 2 ||
        throw(ArgumentError("interpolation arrays must have equal lengths >= 2"))
    all(isfinite,x) && all(isfinite,y) && all(diff(x) .> 0) ||
        throw(ArgumentError("finite values and strictly increasing abscissas required"))
    x0 = Float64(q.x0)
    isfinite(x0) || throw(ArgumentError("nonfinite x0"))
    i = clamp(searchsortedlast(x,x0),1,length(x)-1)
    slope = (y[i+1]-y[i])/(x[i+1]-x[i])
    (converged=true,y0=y[i]+slope*(x0-x[i]),dydx0=slope,d2ydx20=0.0,
     extrapolated=x0 < x[1] || x0 > x[end])
end

function single_name(q)
    q.species isa AbstractVector && length(q.species)==1 ||
        throw(ArgumentError("this correlation requires exactly one species"))
    strip(String(q.species[1]))
end

function cp_solid(q::NamedTuple)
    name = single_name(q)
    T = positive(q.T_K,"T_K")
    haskey(SOLID_DATA,name) || throw(ArgumentError("no solid Cp table for $name"))
    table = SOLID_DATA[name]
    table[1,1] <= T <= table[end,1] ||
        throw(DomainError(T,"temperature outside the supplied solid Cp table"))
    v = intext_linear((x=table[:,1],y=4.184 .* table[:,2],x0=T))
    (converged=true,Cpsolid=v.y0,dCpsolid_dT=v.dydx0)
end

const GROUP_CH3 = (19.500,-0.00808,1.53e-4,-9.70e-8)
const GROUP_CH2 = (-0.909,0.09500,-0.54e-4,1.19e-8)
const GROUP_AROMATIC_SOURCE = (2.140,5.74e-2,1.64e-6,1.59e-8)
const GROUP_CN_SOURCE = (36.500,7.33e-2,1.84e-4,1.03e-7)

linearfit(T,T1,T2,C1,C2) = C2 + (C2-C1)/(T2-T1)*(T-T2)

function cp0_value(name,T)
    name == "N2" && return 16.8
    name == "CH4" && return linearfit(T,90.729,100.0,43.5,44.0)
    name == "C2H6" && return linearfit(T,90.36,100.0,2.6,4.60)
    name == "C3H8" && return linearfit(T,89.49,200.0,-8.46700,20.542187)
    groups = if name == "ethylphenol"
        [(1,GROUP_CH3),(1,GROUP_CH2),
         (4,(-2.140,5.74e-2,-1.64e-6,-1.59e-8)),
         (2,(-8.2500,1.010e-1,-1.42e-4,6.78e-8)),
         (1,(-2.810,0.11100,-1.16e-4,4.94e-8))]
    elseif name == "octane"
        [(2,GROUP_CH3),(6,GROUP_CH2)]
    elseif name == "C4H10"
        [(2,GROUP_CH3),(2,GROUP_CH2)]
    elseif name in ("benzene","C6H6")
        [(6,GROUP_AROMATIC_SOURCE)]
    elseif name == "CH3CN"
        [(1,GROUP_CH3),(1,GROUP_CN_SOURCE)]
    elseif name == "HCN"
        [(1,GROUP_CN_SOURCE)]
    else
        throw(ArgumentError("no source ideal-gas Cp correlation for $name"))
    end
    sums = [sum(count*coeff[j] for (count,coeff) in groups) for j in 1:4]
    (sums[1]-37.93) + (sums[2]+0.210)*T +
        (sums[3]-3.91e-4)*T^2 + (sums[4]+2.06e-7)*T^3
end

function cp0_idealgas_joback(q::NamedTuple)
    name = single_name(q)
    T = positive(q.T_K,"T_K")
    cp = cp0_value(name,T)
    (converged=isfinite(cp),Cp0_idealgas=cp,
     message="source calibration/polynomial retained, including possible negative values")
end

function cpcv_ssound(q::NamedTuple)
    v = named_parameters(q)
    T, P = positive(q.T_K,"T_K"), positive(q.P_Pa,"P_Pa")
    phase = phasecheck(q.phase)
    s = state_internal(T,P,v.x,v.m,v.sig,v.e,v.mw,v.ka+T*v.kb,phase)
    if !s.converged
        return (converged=false,message=s.message,rho=NaN,Cp=NaN,Cv=NaN,ssound=NaN)
    end
    c = s.rho_mol_m3
    dt, dc = 1e-3*T, 1e-3*c
    evalp(t,r) = evaluate_pressure(t,r,v.x,v.m,v.sig,v.e,v.ka+t*v.kb)
    base = evalp(T,c)
    tm, tp = evalp(T-dt,c), evalp(T+dt,c)
    rm, rp = evalp(T,c-dc), evalp(T,c+dc)
    aTT = (tp.Ares_J_mol-2*base.Ares_J_mol+tm.Ares_J_mol)/dt^2
    cp0 = sum(v.x[i]*cp0_value(v.names[i],T) for i in eachindex(v.x))
    Cv = cp0-R-T*aTT
    rho = s.rho_kg_m3
    k_T = inv(c*(rp.P_Pa-rm.P_Pa)/(2*dc))
    alpha = k_T*(tp.P_Pa-tm.P_Pa)/(2*dt)
    # Default faithfully retains the source's arithmetic mean molecular mass.
    # A correction is available explicitly, without changing the Cp0 fits.
    corrected = Bool(get(q,:correct_mixture_mass,false))
    M = corrected ? sum(v.x.*v.mw)/1000 : sum(v.mw)/length(v.mw)/1000
    Cp = Cv + T*alpha^2/k_T/rho*M
    w2 = Cp/Cv/k_T/rho
    physical = all(isfinite,(Cp,Cv,k_T,alpha,w2)) &&
               Cp > 0 && Cv > 0 && k_T > 0 && w2 > 0
    (converged=physical, rho=rho, Cp=Cp, Cv=Cv,
     ssound=physical ? sqrt(w2) : NaN, Cp0_idealgas=cp0,
     k_T=k_T, alpha=alpha, molmass_average=M,
     message=physical ? "ok" : "source caloric correlation or state gives nonphysical heat capacity/sound speed",
     mass_average_mode=corrected ? "mole-weighted correction" : "source arithmetic mean")
end

function alphaV(q::NamedTuple)
    v = named_parameters(q)
    T, P = positive(q.T_K,"T_K"), positive(q.P_Pa,"P_Pa")
    ph = phasecheck(q.phase)
    density(t) = state_internal(t,P,v.x,v.m,v.sig,v.e,v.mw,v.ka+t*v.kb,ph;
                               caloric=false)
    s, lo, hi = density(T), density(T*(1-1e-4)), density(T*(1+1e-4))
    ok = s.converged && lo.converged && hi.converged
    a = ok ? -(hi.rho_kg_m3-lo.rho_kg_m3)/(2e-4*T*s.rho_kg_m3) : NaN
    (converged=ok && isfinite(a), alpha_V=a, rho=s.rho_kg_m3,
     message=ok ? "ok" : "density solve failed during thermal expansion calculation")
end

# Reproduce the optional source pcsaft_PT hressRT calculation, which is
# not the thermodynamic fixed-density reduced-Helmholtz derivative.
function source_enthalpy(q::NamedTuple)
    v = named_parameters(q)
    T, P = positive(q.T_K,"T_K"), positive(q.P_Pa,"P_Pa")
    ph = phasecheck(q.phase)
    k = v.ka+T*v.kb
    st(t) = state_internal(t,P,v.x,v.m,v.sig,v.e,v.mw,k,ph; caloric=false)
    s, lo, hi = st(T), st(T*(1-1e-4)), st(T*(1+1e-4))
    ok = s.converged && lo.converged && hi.converged
    h = ok ? -(hi.Ares_J_mol-lo.Ares_J_mol)/(2e-4*T*R)+s.Z-1 : NaN
    (converged=ok && isfinite(h),hressRT=h,
     message="legacy source expression at fixed P and fixed kij; not corrected residual enthalpy")
end

# Paper-only Appendix B correlation: never used to fill a missing database row.
function alkane_parameters(q::NamedTuple)
    M = positive(q.molar_mass_g_mol,"molar_mass_g_mol")
    M >= 16.043 || throw(DomainError(M,"Appendix B correlation is for n-alkanes"))
    f = (M-16.043)/M
    g = f*(M-2*16.043)/M
    sig = 3.7039 - 0.3226*f + 0.6907*g
    m = M*(0.06233 - 0.02236*f - 0.01563*g)
    e = 150.03 + 80.68*f + 38.96*g
    (converged=true,numseg=m,segdiam=sig,segenerg=e,molmass=M/1000,
     message="Gross and Sadowski Appendix B n-alkane correlation; polymer values are extrapolations")
end