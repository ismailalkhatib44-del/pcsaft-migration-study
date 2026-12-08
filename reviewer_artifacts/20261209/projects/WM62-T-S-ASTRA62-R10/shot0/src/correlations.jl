# The original solid heat capacity tables are in cal/(mol K).
# The independent variables are temperatures in kelvin.
const SOLID_TABLES = Dict(
"C4H10" => (
[12.73,15.05,18.44,22.36,26.71,31.53,36.89,42.03,48.87,54.59,
 59.62,60.72,65.35,66.27,72.30,74.07,79.32,85.76,88.39,92.28,
 96.29,98.17,103.55,113.77,119.80,126.78,130.17,133.39,139.88,142.22,
 149.50,156.03,162.29,168.49,174.59,180.83,186.63,191.76,196.83,203.24,
 209.00,215.94,222.71,230.81,238.43,247.01,251.43,262.04,268.14],
[0.484,0.793,1.510,2.455,3.419,4.724,5.862,6.980,8.426,9.412,
 10.276,10.412,11.242,11.313,12.109,12.412,13.161,14.052,14.367,14.927,
 15.41,15.72,16.39,19.92,20.13,20.47,20.74,21.19,27.07,27.12,
 27.42,27.73,27.71,27.92,27.92,27.99,28.22,28.32,28.51,28.71,
 28.78,29.11,29.29,29.62,29.84,30.36,30.89,31.30,31.46]),
"C6H6" => (
[13.0,14.0,15.0,20.0,25.0,30.0,35.0,40.0,45.0,50.0,
 55.0,60.0,65.0,70.0,75.0,80.0,85.0,90.0,95.0,100.0,
 110.0,120.0,130.0,140.0,150.0,160.0,170.0,180.0,190.0,200.0,
 210.0,220.0,230.0,240.0,250.0,260.0,270.0,278.69,280.0],
[0.685,0.830,0.995,2.000,3.145,4.300,5.385,6.340,7.165,7.885,
 8.505,9.065,9.540,9.975,10.375,10.750,11.105,11.430,11.745,12.050,
 12.670,13.310,14.000,14.700,15.450,16.230,17.090,18.020,18.980,20.010,
 21.140,22.320,23.550,24.880,26.300,27.760,29.310,30.760,31.59]),
"CH3CN" => (
collect(20.0:5.0:235.0),
[0.882,1.595,2.407,3.253,4.075,4.846,5.570,6.247,6.868,7.438,
 7.959,8.456,8.933,9.386,9.817,10.22,10.62,11.00,11.38,11.76,
 12.14,12.51,12.88,13.24,13.60,13.98,14.34,14.71,15.08,15.45,
 15.82,16.19,16.55,16.92,17.30,17.66,18.04,18.41,18.78,19.15,
 17.73,18.10,20.91,20.96]),
"HCN" => (
[79.79,84.93,89.95,94.97,102.06,106.94,111.60,116.85,122.48,124.67,
 127.73,133.19,133.34,138.42,141.10,143.62,148.75,149.34,154.04,157.89,
 159.29,163.70,164.43,166.30,166.40,168.23,169.55,170.20,171.27,172.31,
 172.73,174.42,175.81,177.04,177.58,181.51,183.61,190.30,196.32,202.10,
 207.76,213.43,224.74,230.94,236.66,242.51,248.43,254.14,266.57],
[6.795,7.158,7.456,7.718,8.126,8.349,8.599,8.833,9.034,9.121,
 9.244,9.453,9.468,9.631,9.780,9.882,10.040,10.120,10.270,10.420,
 10.440,10.630,10.620,10.700,10.720,10.810,11.930,12.190,11.680,11.230,
 10.930,10.950,10.960,11.010,11.040,11.190,11.250,11.520,11.760,12.020,
 12.220,12.490,13.080,13.420,13.770,14.090,14.470,14.790,16.920])
)

function _interpolate(x,y,t)
    length(x)==length(y) && length(x)>=2 ||
        throw(DimensionMismatch("interpolation requires equal-length vectors with at least two points"))
    all(diff(x) .> 0) || throw(ArgumentError("grid must be strictly increasing"))
    isfinite(t) || throw(ArgumentError("nonfinite interpolation coordinate"))
    i = clamp(searchsortedlast(x,t),1,length(x)-1)
    slope = (y[i+1]-y[i])/(x[i+1]-x[i])
    value = t==last(x) ? last(y) : y[i]+(t-x[i])*slope
    return (converged=true,y0=value,dydx0=slope,d2ydx20=0.0,
            extrapolated=t<first(x) || t>last(x))
end

function intext_linear(q::NamedTuple)
    return _interpolate(_vec(q.x,"x"),_vec(q.y,"y"),Float64(q.x0))
end

function _single(q)
    names = _names(q)
    length(names)==1 || throw(ArgumentError("a single compound is required"))
    return names[1]
end

function cp_solid(q::NamedTuple)
    name = _single(q)
    haskey(SOLID_TABLES,name) ||
        throw(ArgumentError("no solid heat capacity data for $name"))
    T = _positive(q.T_K,"T_K")
    grid,cp = SOLID_TABLES[name]
    first(grid)<=T<=last(grid) ||
        throw(DomainError(T,"temperature outside solid heat capacity table for $name"))
    v = _interpolate(grid,cp,T)
    return (converged=true,Cpsolid=4.184*v.y0)
end

# The active coefficients and signs below follow Cordier's source.
const CH3_GROUP = (19.500,-0.00808,1.53e-4,-9.70e-8)
const CH2_GROUP = (-0.909,0.09500,-0.54e-4,1.19e-8)
const CN_GROUP = (36.500,7.33e-2,1.84e-4,1.03e-7)
const BENZENE_CH = (2.140,5.74e-2,1.64e-6,1.59e-8)
const PHENOL_CH = (-2.140,5.74e-2,-1.64e-6,-1.59e-8)
const PHENOL_C = (-8.2500,1.010e-1,-1.42e-4,6.78e-8)
const ACOH_GROUP = (-2.810,0.11100,-1.16e-4,4.94e-8)

function _joback(T,groups)
    a,b,c,d = 0.0,0.0,0.0,0.0
    for (count,g) in groups
        a += count*g[1]
        b += count*g[2]
        c += count*g[3]
        d += count*g[4]
    end
    return (a-37.93)+(b+0.210)*T+(c-3.91e-4)*T^2+(d+2.06e-7)*T^3
end

_line(T,t1,t2,v1,v2) = v2+(T-t2)*(v2-v1)/(t2-t1)

function _cp0(name,T)
    if name=="N2"
        return 16.8
    elseif name=="CH4"
        return _line(T,90.729,100.0,43.5,44.0)
    elseif name=="C2H6"
        return _line(T,90.36,100.0,2.6,4.60)
    elseif name=="C3H8"
        return _line(T,89.49,200.0,-8.46700,20.542187)
    elseif name=="ethylphenol"
        return _joback(T,((1,CH3_GROUP),(1,CH2_GROUP),(4,PHENOL_CH),
                          (2,PHENOL_C),(1,ACOH_GROUP)))
    elseif name=="octane"
        return _joback(T,((2,CH3_GROUP),(6,CH2_GROUP)))
    elseif name=="C4H10"
        return _joback(T,((2,CH3_GROUP),(2,CH2_GROUP)))
    elseif name=="benzene" || name=="C6H6"
        return _joback(T,((6,BENZENE_CH),))
    elseif name=="CH3CN"
        return _joback(T,((1,CH3_GROUP),(1,CN_GROUP)))
    elseif name=="HCN"
        return _joback(T,((1,CN_GROUP),))
    end
    throw(ArgumentError("no source ideal heat capacity correlation for $name"))
end

function cp0_idealgas_joback(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    v = _cp0(_single(q),T)
    isfinite(v) || throw(DomainError(T,"nonfinite heat capacity"))
    return (converged=true,Cp0_idealgas=v)
end