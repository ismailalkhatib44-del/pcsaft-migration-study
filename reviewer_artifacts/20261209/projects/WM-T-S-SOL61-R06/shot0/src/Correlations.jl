# Active source Joback groups. Signs are preserved, including the source's
# positive benzene and nitrile coefficients; no literature replacement is made.
const JOBACK_GROUPS = Dict(
    "CH3" => (19.500, -0.00808, 1.53e-4, -9.70e-8),
    "CH2" => (-0.909, 0.09500, -0.54e-4, 1.19e-8),
    "aromatic_CH_ethylphenol" => (-2.140, 5.74e-2, -1.64e-6, -1.59e-8),
    "aromatic_C" => (-8.2500, 1.010e-1, -1.42e-4, 6.78e-8),
    "ACOH" => (-2.810, 0.11100, -1.16e-4, 4.94e-8),
    "aromatic_CH_benzene" => (2.140, 5.74e-2, 1.64e-6, 1.59e-8),
    "CN" => (36.500, 7.33e-2, 1.84e-4, 1.03e-7)
)
const JOBACK_COUNTS = Dict(
    "ethylphenol" => ["CH3"=>1, "CH2"=>1, "aromatic_CH_ethylphenol"=>4,
                     "aromatic_C"=>2, "ACOH"=>1],
    "octane" => ["CH3"=>2, "CH2"=>6],
    "C4H10" => ["CH3"=>2, "CH2"=>2],
    "C6H6" => ["aromatic_CH_benzene"=>6],
    "benzene" => ["aromatic_CH_benzene"=>6],
    "CH3CN" => ["CH3"=>1, "CN"=>1],
    "HCN" => ["CN"=>1]
)

function cp0_value(name::AbstractString, T::Float64)
    name == "N2" && return 16.8
    if name == "CH4"
        return 44.0 + (44.0-43.5)/(100.0-90.729)*(T-100.0)
    elseif name == "C2H6"
        return 4.60 + (4.60-2.6)/(100.0-90.36)*(T-100.0)
    elseif name == "C3H8"
        return 20.542187 + (20.542187+8.46700)/(200.0-89.49)*(T-200.0)
    end
    haskey(JOBACK_COUNTS, name) ||
        throw(ArgumentError("no active source ideal-gas heat-capacity correlation for $name"))
    sums = zeros(4)
    for (group, count) in JOBACK_COUNTS[name]
        coeff = JOBACK_GROUPS[group]
        for i in 1:4
            sums[i] += count*coeff[i]
        end
    end
    return sums[1]-37.93 + (sums[2]+0.210)*T +
        (sums[3]-3.91e-4)*T^2 + (sums[4]+2.06e-7)*T^3
end

function one_species(q::NamedTuple)
    q.species isa AbstractVector && length(q.species) == 1 ||
        throw(ArgumentError("this correlation requires a one-element species vector"))
    q.species[1] isa AbstractString || throw(ArgumentError("species name must be a string"))
    return strip(String(q.species[1]))
end

function cp0_idealgas_joback(q::NamedTuple)
    name = one_species(q)
    T = positive_scalar(q.T_K, "T_K")
    Cp0_idealgas = cp0_value(name, T)
    return (; converged=true, Cp0_idealgas)
end

# Experimental source ordinates remain in cal/(mol K); multiply by 4.184
# only when producing Cpsolid. Anomalies and points above reported melting
# temperatures are intentionally retained.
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

function linear_value(x, y, x0; extrapolate=true)
    length(x) == length(y) && length(x) >= 2 ||
        throw(ArgumentError("interpolation requires equal-length vectors with at least two points"))
    xx, yy = Float64.(x), Float64.(y)
    all(isfinite, xx) && all(isfinite, yy) && isfinite(x0) ||
        throw(ArgumentError("interpolation data must be finite"))
    all(diff(xx) .> 0) || throw(ArgumentError("abscissae must be strictly increasing"))
    if !extrapolate && !(xx[1] <= x0 <= xx[end])
        throw(DomainError(x0, "temperature lies outside the supplied experimental table"))
    end
    i = clamp(searchsortedlast(xx, x0), 1, length(xx)-1)
    slope = (yy[i+1]-yy[i])/(xx[i+1]-xx[i])
    return yy[i]+slope*(x0-xx[i]), slope
end

function intext_linear(q::NamedTuple)
    y0, dydx0 = linear_value(q.x, q.y, Float64(q.x0);
                             extrapolate=get(q, :extrapolate, true))
    return (; converged=true, y0, dydx0, d2ydx20=0.0,
             extrapolated=q.x0 < first(q.x) || q.x0 > last(q.x))
end

function cp_solid(q::NamedTuple)
    name = one_species(q)
    T = positive_scalar(q.T_K, "T_K")
    haskey(SOLID_TABLES, name) ||
        throw(ArgumentError("no supplied solid heat-capacity table for $name"))
    temperatures, cps = SOLID_TABLES[name]
    y, _ = linear_value(temperatures, cps, T; extrapolate=false)
    return (; converged=true, Cpsolid=4.184*y)
end

function resol_sys2x2(q::NamedTuple)
    size(q.A) == (2,2) && length(q.B) == 2 ||
        throw(ArgumentError("resol_sys2x2 requires a 2 by 2 matrix and a two-element vector"))
    A, B = Float64.(q.A), Float64.(q.B)
    all(isfinite, A) && all(isfinite, B) || throw(ArgumentError("linear system must be finite"))
    det = A[1,1]*A[2,2]-A[2,1]*A[1,2]
    det != 0 || throw(ConvergenceError("singular 2 by 2 linear system"))
    X = [(B[1]*A[2,2]-B[2]*A[1,2])/det,
         (A[1,1]*B[2]-A[2,1]*B[1])/det]
    return (; converged=all(isfinite, X), X, det)
end

function concapath(q::NamedTuple)
    res = rstrip(String(q.sub1))*"/"*rstrip(String(q.sub2))
    return (; converged=true, res)
end

function numerical_properties(q::NamedTuple)
    return (; converged=true, epsilon_real=eps(Float64),
             huge_real=floatmax(Float64), tiny_normal=floatmin(Float64),
             precision_decimal=15, storage_bits=64, julia_version=string(VERSION))
end