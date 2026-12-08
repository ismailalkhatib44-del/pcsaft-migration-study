# Original solid tables. Temperatures in K, heat capacities in cal/(mol K).
const SOLID_DATA = Dict(
    "C4H10" => (
        [12.73,15.05,18.44,22.36,26.71,31.53,36.89,42.03,48.87,54.59,
         59.62,60.72,65.35,66.27,72.30,74.07,79.32,85.76,88.39,92.28,
         96.29,98.17,103.55,113.77,119.80,126.78,130.17,133.39,139.88,
         142.22,149.50,156.03,162.29,168.49,174.59,180.83,186.63,191.76,
         196.83,203.24,209.00,215.94,222.71,230.81,238.43,247.01,251.43,
         262.04,268.14],
        [0.484,0.793,1.510,2.455,3.419,4.724,5.862,6.980,8.426,9.412,
         10.276,10.412,11.242,11.313,12.109,12.412,13.161,14.052,14.367,
         14.927,15.41,15.72,16.39,19.92,20.13,20.47,20.74,21.19,27.07,
         27.12,27.42,27.73,27.71,27.92,27.92,27.99,28.22,28.32,28.51,
         28.71,28.78,29.11,29.29,29.62,29.84,30.36,30.89,31.30,31.46]),
    "C6H6" => (
        [13.0,14.0,15.0,20.0,25.0,30.0,35.0,40.0,45.0,50.0,55.0,60.0,
         65.0,70.0,75.0,80.0,85.0,90.0,95.0,100.0,110.0,120.0,130.0,
         140.0,150.0,160.0,170.0,180.0,190.0,200.0,210.0,220.0,230.0,
         240.0,250.0,260.0,270.0,278.69,280.0],
        [0.685,0.830,0.995,2.000,3.145,4.300,5.385,6.340,7.165,7.885,
         8.505,9.065,9.540,9.975,10.375,10.750,11.105,11.430,11.745,
         12.050,12.670,13.310,14.000,14.700,15.450,16.230,17.090,
         18.020,18.980,20.010,21.140,22.320,23.550,24.880,26.300,
         27.760,29.310,30.760,31.59]),
    "CH3CN" => (
        collect(20.0:5.0:235.0),
        [0.882,1.595,2.407,3.253,4.075,4.846,5.570,6.247,6.868,7.438,
         7.959,8.456,8.933,9.386,9.817,10.22,10.62,11.00,11.38,11.76,
         12.14,12.51,12.88,13.24,13.60,13.98,14.34,14.71,15.08,15.45,
         15.82,16.19,16.55,16.92,17.30,17.66,18.04,18.41,18.78,19.15,
         17.73,18.10,20.91,20.96]),
    "HCN" => (
        [79.79,84.93,89.95,94.97,102.06,106.94,111.60,116.85,122.48,
         124.67,127.73,133.19,133.34,138.42,141.10,143.62,148.75,149.34,
         154.04,157.89,159.29,163.70,164.43,166.30,166.40,168.23,169.55,
         170.20,171.27,172.31,172.73,174.42,175.81,177.04,177.58,181.51,
         183.61,190.30,196.32,202.10,207.76,213.43,224.74,230.94,236.66,
         242.51,248.43,254.14,266.57],
        [6.795,7.158,7.456,7.718,8.126,8.349,8.599,8.833,9.034,9.121,
         9.244,9.453,9.468,9.631,9.780,9.882,10.040,10.120,10.270,10.420,
         10.440,10.630,10.620,10.700,10.720,10.810,11.930,12.190,11.680,
         11.230,10.930,10.950,10.960,11.010,11.040,11.190,11.250,11.520,
         11.760,12.020,12.220,12.490,13.080,13.420,13.770,14.090,14.470,
         14.790,16.920])
)

function _linear(x,y,x0)
    n = length(x)
    _require(n == length(y) && n >= 2,"interpolation needs equal vectors of length at least two")
    _require(isfinite(x0) && all(isfinite,x) && all(isfinite,y),"nonfinite interpolation data")
    _require(all(i -> x[i+1] > x[i],1:n-1),"grid must be strictly increasing")
    i = clamp(searchsortedlast(x,x0),1,n-1)
    slope = (y[i+1]-y[i])/(x[i+1]-x[i])
    value = x0 == x[end] ? y[end] : y[i] + slope*(x0-x[i])
    return (converged=true,y0=value,dydx0=slope,d2ydx20=0.0,
            extrapolated=x0 < x[1] || x0 > x[end])
end

function intext_linear(q::NamedTuple)
    return _linear(_vec(q.x,"x"),_vec(q.y,"y"),Float64(q.x0))
end

function _one_name(q)
    names = _names(q)
    _require(length(names) == 1,"a single compound is required")
    return names[1]
end

function cp_solid(q::NamedTuple)
    name = _one_name(q)
    T = _positive(q.T_K,"T_K")
    _require(haskey(SOLID_DATA,name),"no solid heat capacity for $name")
    temps,cp = SOLID_DATA[name]
    _require(first(temps) <= T <= last(temps),
             "solid heat capacity outside the tabulated range for $name")
    w = _linear(temps,cp,T)
    return (converged=true,Cpsolid=4.184*w.y0,
            dCpsolid_dT=4.184*w.dydx0,Tmin_K=first(temps),Tmax_K=last(temps))
end

# Preserve the active source coefficients, including its distinct signs
# for the aromatic CH group in benzene and ethylphenol.
const METHYL = (19.500,-0.00808,1.53e-4,-9.70e-8)
const METHYLENE = (-0.909,0.09500,-0.54e-4,1.19e-8)
const NITRILE = (36.500,7.33e-2,1.84e-4,1.03e-7)
const BENZENE_CH = (2.140,5.74e-2,1.64e-6,1.59e-8)
const PHENOL_CH = (-2.140,5.74e-2,-1.64e-6,-1.59e-8)
const PHENOL_C = (-8.2500,1.010e-1,-1.42e-4,6.78e-8)
const PHENOL_OH = (-2.810,0.11100,-1.16e-4,4.94e-8)

const JOBACK_GROUPS = Dict(
    "ethylphenol" => [(1,METHYL),(1,METHYLENE),(4,PHENOL_CH),(2,PHENOL_C),(1,PHENOL_OH)],
    "octane" => [(2,METHYL),(6,METHYLENE)],
    "C4H10" => [(2,METHYL),(2,METHYLENE)],
    "C6H6" => [(6,BENZENE_CH)],
    "benzene" => [(6,BENZENE_CH)],
    "CH3CN" => [(1,METHYL),(1,NITRILE)],
    "HCN" => [(1,NITRILE)]
)

const CP_FITS = Dict(
    "CH4" => (90.729,100.0,43.5,44.0),
    "C2H6" => (90.36,100.0,2.6,4.60),
    "C3H8" => (89.49,200.0,-8.46700,20.542187)
)

function _cp0(name,T)
    if name == "N2"
        return 16.8
    elseif haskey(CP_FITS,name)
        t1,t2,c1,c2 = CP_FITS[name]
        return c2 + (c2-c1)/(t2-t1)*(T-t2)
    end
    _require(haskey(JOBACK_GROUPS,name),"no ideal-gas heat capacity for $name")
    A,B,C,D = 0.0,0.0,0.0,0.0
    for (count,coeff) in JOBACK_GROUPS[name]
        A += count*coeff[1]
        B += count*coeff[2]
        C += count*coeff[3]
        D += count*coeff[4]
    end
    return A-37.93 + (B+0.210)*T + (C-3.91e-4)*T^2 + (D+2.06e-7)*T^3
end

function cp0_idealgas_joback(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    name = _one_name(q)
    cp = _cp0(name,T)
    _require(isfinite(cp),"nonfinite heat capacity")
    extrapolated = haskey(CP_FITS,name) &&
                   !(CP_FITS[name][1] <= T <= CP_FITS[name][2])
    method = name == "N2" ? "source constant" :
             haskey(CP_FITS,name) ? "source linear fit" : "Joback groups"
    return (converged=true,Cp0_idealgas=cp,method=method,extrapolated=extrapolated)
end

function alphaV(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    ph = _phase(q.phase;stable=false)
    mix = _mixture(q)
    return _attempt() do
        t1,t2 = T*(1-1e-4),T*(1+1e-4)
        rho = _native_state(mix,T,P,ph).rho_kg_m3
        r1 = _native_state(mix,t1,P,ph).rho_kg_m3
        r2 = _native_state(mix,t2,P,ph).rho_kg_m3
        alpha = -(r2-r1)/(t2-t1)/rho
        isfinite(alpha) || _fail("nonfinite thermal expansion")
        (converged=true,alpha_V=alpha,rho=rho)
    end
end

function cpcv_ssound(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    P = _positive(q.P_Pa,"P_Pa")
    ph = _phase(q.phase;stable=false)
    mix = _mixture(q)
    mode = Symbol(get(q,:mass_mode,:source))
    _require(mode in (:source,:mole_weighted),"invalid mass_mode")
    cp0 = sum(mix.x[i]*_cp0(mix.names[i],T) for i in eachindex(mix.x))
    return _attempt() do
        model = _native_model(mix,T)
        state = _native_state(mix,T,P,ph)
        r = state.rho_mol_m3
        rho = state.rho_kg_m3
        pd = 1e-3
        t1,t2 = T*(1-pd),T*(1+pd)
        w = _fixed(model,T,mix.x,r)
        w1 = _fixed(_native_model(mix,t1),t1,mix.x,r)
        w2 = _fixed(_native_model(mix,t2),t2,mix.x,r)
        att = (w2.A-2*w.A+w1.A)/(T*pd)^2
        p1 = _fixed(model,T,mix.x,r*(1-pd)).P
        p2 = _fixed(model,T,mix.x,r*(1+pd)).P
        p2 > p1 || _fail("nonpositive isothermal pressure derivative")
        kt = 2*pd/(p2-p1)
        alpha = kt*(w2.P-w1.P)/(2*T*pd)
        cv = cp0-R_gas-T*att
        mass = mode == :source ? sum(mix.mass)/(1000*length(mix.mass)) :
                                  _mass(model,mix.x)
        cp = cv + T*alpha^2*mass/(kt*rho)
        speed2 = cp/cv/(kt*rho)
        isfinite(speed2) && speed2 > 0 || _fail("sound speed is not real and positive")
        (converged=true,rho=rho,Cp=cp,Cv=cv,ssound=sqrt(speed2),
         Cp0_idealgas=cp0,k_T=kt,alpha=alpha,molmass_average=mass,
         mass_mode=mode,positive_capacities=cp>0 && cv>0)
    end
end