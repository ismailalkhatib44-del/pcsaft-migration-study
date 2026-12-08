# Source caloric correlations, including the source's empirical replacements
# and signs. These are not silently replaced by conventional ideal-gas values.
const GROUP_CH3 = (19.500, -0.00808, 1.53e-4, -9.70e-8)
const GROUP_CH2 = (-0.909, 0.09500, -0.54e-4, 1.19e-8)
const GROUP_CN = (36.500, 7.33e-2, 1.84e-4, 1.03e-7)

function cp0_value(name, T)
    name = strip(String(name))
    name == "N2" && return 16.8
    name == "CH4" && return 43.5 + (44.0-43.5)/(100.0-90.729)*(T-90.729)
    name == "C2H6" && return 2.6 + (4.60-2.6)/(100.0-90.36)*(T-90.36)
    name == "C3H8" && return -8.46700 + (20.542187+8.46700)/(200.0-89.49)*(T-89.49)
    groups = if name == "ethylphenol"
        [(1, GROUP_CH3), (1, GROUP_CH2),
         (4, (-2.140, 5.74e-2, -1.64e-6, -1.59e-8)),
         (2, (-8.2500, 1.010e-1, -1.42e-4, 6.78e-8)),
         (1, (-2.810, 0.11100, -1.16e-4, 4.94e-8))]
    elseif name == "octane"
        [(2, GROUP_CH3), (6, GROUP_CH2)]
    elseif name == "C4H10"
        [(2, GROUP_CH3), (2, GROUP_CH2)]
    elseif name in ("benzene", "C6H6")
        [(6, (2.140, 5.74e-2, 1.64e-6, 1.59e-8))]
    elseif name == "CH3CN"
        [(1, GROUP_CH3), (1, GROUP_CN)]
    elseif name == "HCN"
        [(1, GROUP_CN)]
    else
        throw(ArgumentError("no source Cp0 correlation for $name"))
    end
    s = [sum(n*c[j] for (n,c) in groups) for j in 1:4]
    s[1] - 37.93 + (s[2]+0.210)*T + (s[3]-3.91e-4)*T^2 + (s[4]+2.06e-7)*T^3
end

function single_species(q)
    length(q.species) == 1 || throw(ArgumentError("this correlation requires exactly one species"))
    strip(String(q.species[1]))
end

function cp0_idealgas_joback(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    (converged=true, Cp0_idealgas=cp0_value(single_species(q), T))
end

function solid_table(name)
    lines = readlines(joinpath(@__DIR__, "..", "data", "solid_cp.csv"))
    tx, cy = Float64[], Float64[]
    for line in lines[2:end]
        f = split(line, ',')
        if f[1] == name
            push!(tx, parse(Float64, f[2]))
            push!(cy, 4.184 * parse(Float64, f[3]))
        end
    end
    isempty(tx) && throw(ArgumentError("no source solid Cp table for $name"))
    tx, cy
end

function intext_linear(q::NamedTuple)
    x, y, t = Float64.(q.x), Float64.(q.y), Float64(q.x0)
    length(x) == length(y) && length(x) >= 2 ||
        throw(ArgumentError("interpolation requires equal vectors of length >= 2"))
    all(isfinite, x) && all(isfinite, y) && isfinite(t) ||
        throw(ArgumentError("nonfinite interpolation input"))
    all(diff(x) .> 0) || throw(ArgumentError("abscissas must be strictly increasing"))
    i = clamp(searchsortedlast(x, t), 1, length(x)-1)
    slope = (y[i+1]-y[i])/(x[i+1]-x[i])
    (converged=true, y0=y[i]+slope*(t-x[i]), dydx0=slope, d2ydx20=0.0,
     extrapolated=t < first(x) || t > last(x))
end

function cp_solid(q::NamedTuple)
    name = single_species(q)
    T = positive(q.T_K, "T_K")
    x, y = solid_table(name)
    first(x) <= T <= last(x) || throw(ArgumentError("solid Cp temperature is outside the tabulated interval"))
    ans = intext_linear((x=x, y=y, x0=T))
    (converged=true, Cpsolid=ans.y0)
end

function resol_sys2x2(q::NamedTuple)
    A, B = Matrix{Float64}(q.A), Float64.(q.B)
    size(A) == (2,2) && length(B) == 2 || throw(ArgumentError("expected a 2x2 system"))
    all(isfinite, A) && all(isfinite, B) || throw(ArgumentError("nonfinite linear system"))
    det = A[1,1]*A[2,2]-A[2,1]*A[1,2]
    det == 0 && return (converged=false, X=fill(NaN,2), message="singular 2x2 matrix")
    X = [(B[1]*A[2,2]-B[2]*A[1,2])/det,
         (A[1,1]*B[2]-A[2,1]*B[1])/det]
    (converged=all(isfinite,X), X=X, message="ok")
end

# Source array axes 0:2,0:6 are represented by Julia axes 1:3,1:7.
univ_cst(q::NamedTuple) = (converged=true, a=permutedims(UA), b=permutedims(UB))