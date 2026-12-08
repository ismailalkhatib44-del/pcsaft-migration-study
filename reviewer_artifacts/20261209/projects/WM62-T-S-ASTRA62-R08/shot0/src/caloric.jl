include("solid_data.jl")

function _interpolate(x,y,t)
    n = length(x)
    length(y) == n && n >= 2 || throw(ArgumentError("at least two matching grid points required"))
    all(i -> x[i] < x[i+1],1:n-1) ||
        throw(ArgumentError("interpolation grid must increase strictly"))
    i = clamp(searchsortedlast(x,t),1,n-1)
    a = (y[i+1]-y[i])/(x[i+1]-x[i])
    value = t == x[end] ? y[end] : y[i]+a*(t-x[i])
    return (converged=true,y0=value,dydx0=a,d2ydx20=0.0,
            extrapolated=(t < x[1] || t > x[end]))
end

function intext_linear(q::NamedTuple)
    x = _vector(q.x,"x")
    y = _vector(q.y,"y")
    t = Float64(q.x0)
    isfinite(t) || throw(ArgumentError("nonfinite interpolation coordinate"))
    return _interpolate(x,y,t)
end

function _one_name(q)
    names = _names(q.species)
    length(names) == 1 || throw(ArgumentError("one species is required"))
    return names[1]
end

function cp_solid(q::NamedTuple)
    name = _one_name(q)
    T = _positive(q.T_K,"T_K")
    haskey(SOLID_TABLES,name) ||
        throw(ArgumentError("no solid heat-capacity table for $name"))
    t,cp = SOLID_TABLES[name]
    t[1] <= T <= t[end] ||
        throw(DomainError(T,"outside the measured range $(t[1]) to $(t[end]) K"))
    r = _interpolate(t,cp,T)
    return (converged=true,Cpsolid=4.184*r.y0,Tmin=t[1],Tmax=t[end])
end

# Active empirical fits from cp0_idealgas_joback. The unusual values
# are deliberate source calibrations for speed-of-sound calculations.
const CP0_LINES = Dict(
    "CH4"  => (90.729,100.0,43.5,44.0),
    "C2H6" => (90.36,100.0,2.6,4.60),
    "C3H8" => (89.49,200.0,-8.46700,20.542187)
)

const METHYL = (19.500,-0.00808,1.53e-4,-9.70e-8)
const METHYLENE = (-0.909,0.09500,-0.54e-4,1.19e-8)
const CYANO = (36.500,7.33e-2,1.84e-4,1.03e-7)
const AROMATIC_CH = (2.140,5.74e-2,1.64e-6,1.59e-8)

# Preserve the signs used for the aromatic groups in each source branch.
const JOBACK_GROUPS = Dict(
    "ethylphenol" => [(1,METHYL),(1,METHYLENE),
                      (4,(-2.140,5.74e-2,-1.64e-6,-1.59e-8)),
                      (2,(-8.2500,1.010e-1,-1.42e-4,6.78e-8)),
                      (1,(-2.810,0.11100,-1.16e-4,4.94e-8))],
    "octane" => [(2,METHYL),(6,METHYLENE)],
    "C4H10" => [(2,METHYL),(2,METHYLENE)],
    "benzene" => [(6,AROMATIC_CH)],
    "C6H6" => [(6,AROMATIC_CH)],
    "CH3CN" => [(1,METHYL),(1,CYANO)],
    "HCN" => [(1,CYANO)]
)

function _cp0(name,T)
    name == "N2" && return 16.8
    if haskey(CP0_LINES,name)
        t1,t2,c1,c2 = CP0_LINES[name]
        return c2+(c2-c1)/(t2-t1)*(T-t2)
    end
    haskey(JOBACK_GROUPS,name) ||
        throw(ArgumentError("no source ideal-gas Cp correlation for $name"))
    g = JOBACK_GROUPS[name]
    s = ntuple(j -> sum(n*v[j] for (n,v) in g),4)
    return (s[1]-37.93)+(s[2]+0.210)*T+
           (s[3]-3.91e-4)*T^2+(s[4]+2.06e-7)*T^3
end

function cp0_idealgas_joback(q::NamedTuple)
    name = _one_name(q)
    T = _positive(q.T_K,"T_K")
    cp = _cp0(name,T)
    isfinite(cp) || throw(ErrorException("nonfinite ideal-gas heat capacity"))
    outside = false
    if haskey(CP0_LINES,name)
        t1,t2,_,_ = CP0_LINES[name]
        outside = !(t1 <= T <= t2)
    end
    return (converged=true,Cp0_idealgas=cp,extrapolated=outside)
end

function _caloric_sample(T,rho,x,p)
    c = _prepare(T,x,p)
    return _basic(c,c.scale*rho/_mass(p,x))
end

function cpcv_ssound(q::NamedTuple)
    ph = _native_phase(q)
    names,x,p = _named_model(q)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    rho = _mass_density(T,P,x,p,ph)
    pd = 1e-3
    center = _caloric_sample(T,rho,x,p)
    tm = _caloric_sample(T*(1-pd),rho,x,p)
    tp = _caloric_sample(T*(1+pd),rho,x,p)
    rm = _caloric_sample(T,rho*(1-pd),x,p)
    rp = _caloric_sample(T,rho*(1+pd),x,p)
    att = (tp.Ares_J_mol-2*center.Ares_J_mol+tm.Ares_J_mol)/(T*pd)^2
    stiffness = (rp.P_Pa-rm.P_Pa)/(2*pd)
    stiffness > 0 && isfinite(stiffness) ||
        throw(DomainError(stiffness,"nonpositive isothermal stiffness"))
    kT = inv(stiffness)
    alpha = kT*(tp.P_Pa-tm.P_Pa)/(2*T*pd)
    cp0 = sum(x[i]*_cp0(names[i],T) for i in eachindex(x))
    cv = cp0-p.units.R-T*att

    # The Fortran routine uses the unweighted arithmetic mean here.
    # Supply a separately named mole-weighted correction as well.
    source_mass = sum(p.mass)/length(p.mass)
    mixture_mass = _mass(p,x)
    factor = T*alpha^2/(kT*rho)
    cp = cv+factor*source_mass
    cp_corrected = cv+factor*mixture_mass
    v2 = cp/cv/kT/rho
    v2_corrected = cp_corrected/cv/kT/rho
    all(isfinite,(cp,cv,alpha,kT,v2,cp_corrected,v2_corrected)) ||
        throw(ErrorException("nonfinite caloric property"))
    v2 >= 0 || throw(DomainError(v2,"source speed of sound is not real"))
    return (converged=true,rho=rho,Cp=cp,Cv=cv,ssound=sqrt(v2),
            Cp0_idealgas=cp0,k_T=kT,alpha=alpha,
            Cp_corrected=cp_corrected,
            ssound_corrected=v2_corrected >= 0 ? sqrt(v2_corrected) : NaN,
            molmass_average=source_mass,molar_mass_bar=mixture_mass)
end