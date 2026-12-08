const SOLID_FILES = Dict(
    "C4H10" => "cp_solid_C4H10.csv",
    "C6H6" => "cp_solid_C6H6.csv",
    "CH3CN" => "cp_solid_CH3CN.csv",
    "HCN" => "cp_solid_HCN.csv",
)

function intext_linear(q::NamedTuple)
    x, y, x0 = Float64.(q.grid_x), Float64.(q.grid_y), Float64(q.x0)
    length(x) == length(y) && length(x) >= 2 ||
        throw(ArgumentError("interpolation requires equal arrays of length >= 2"))
    all(isfinite, x) && all(isfinite, y) && isfinite(x0) ||
        throw(ArgumentError("interpolation arguments must be finite"))
    all(diff(x) .> 0) || throw(ArgumentError("grid must be strictly increasing"))
    i = clamp(searchsortedlast(x, x0), 1, length(x)-1)
    slope = (y[i+1]-y[i])/(x[i+1]-x[i])
    return (y0=y[i] + slope*(x0-x[i]), dydx0=slope, d2ydx20=0.0,
            extrapolated=x0 < first(x) || x0 > last(x), converged=true)
end

function single_species(q)
    length(q.species) == 1 || throw(ArgumentError("this correlation requires one species"))
    return strip(String(q.species[1]))
end

function cp_solid(q::NamedTuple)
    name = single_species(q)
    haskey(SOLID_FILES, name) || throw(ArgumentError("no solid heat-capacity table for $name"))
    T = positive(q.T_K, "T_K")
    lines = readlines(joinpath(DATA_DIR, SOLID_FILES[name]))
    rows = [parse.(Float64, split(line, ',')) for line in lines[2:end] if !isempty(strip(line))]
    temps = [row[1] for row in rows]
    cps = [4.184row[2] for row in rows]
    first(temps) <= T <= last(temps) ||
        throw(ArgumentError("temperature outside supplied solid heat-capacity table"))
    v = intext_linear((grid_x=temps, grid_y=cps, x0=T))
    return (Cpsolid=v.y0, converged=true)
end

const CH3_GROUP = (19.500, -0.00808, 1.53e-4, -9.70e-8)
const CH2_GROUP = (-0.909, 0.09500, -0.54e-4, 1.19e-8)
const CN_GROUP = (36.500, 7.33e-2, 1.84e-4, 1.03e-7)
const AROMATIC_POS_GROUP = (2.140, 5.74e-2, 1.64e-6, 1.59e-8)

function group_cp(T, groups)
    coeff = zeros(4)
    for (count, group) in groups
        coeff .+= count .* collect(group)
    end
    a, b, c, d = coeff
    return (a-37.93) + (b+0.210)*T + (c-3.91e-4)*T^2 + (d+2.06e-7)*T^3
end

function ideal_cp(name, T)
    name == "N2" && return 16.8
    name == "CH4" && return 43.5 + (44.0-43.5)/(100.0-90.729)*(T-90.729)
    name == "C2H6" && return 2.6 + (4.60-2.6)/(100.0-90.36)*(T-90.36)
    name == "C3H8" && return -8.46700 +
        (20.542187+8.46700)/(200.0-89.49)*(T-89.49)
    name == "C4H10" && return group_cp(T, ((2,CH3_GROUP),(2,CH2_GROUP)))
    name == "octane" && return group_cp(T, ((2,CH3_GROUP),(6,CH2_GROUP)))
    name in ("C6H6","benzene") && return group_cp(T, ((6,AROMATIC_POS_GROUP),))
    name == "CH3CN" && return group_cp(T, ((1,CH3_GROUP),(1,CN_GROUP)))
    name == "HCN" && return group_cp(T, ((1,CN_GROUP),))
    if name == "ethylphenol"
        return group_cp(T, (
            (1,CH3_GROUP), (1,CH2_GROUP),
            (4,(-2.140,5.74e-2,-1.64e-6,-1.59e-8)),
            (2,(-8.2500,1.010e-1,-1.42e-4,6.78e-8)),
            (1,(-2.810,0.11100,-1.16e-4,4.94e-8))))
    end
    throw(ArgumentError("no supplied active ideal heat-capacity correlation for $name"))
end

function cp0_idealgas_joback(q::NamedTuple)
    T = positive(q.T_K, "T_K")
    value = ideal_cp(single_species(q), T)
    return (Cp0_idealgas=value, converged=isfinite(value))
end

function univ_cst(q::NamedTuple)
    return (a=permutedims(A), b=permutedims(B), converged=true)
end

function paper_parameters(q::NamedTuple)
    rows = Dict{String,NamedTuple}()
    lines = readlines(joinpath(DATA_DIR, "gross2001_parameters.tsv"))
    for line in lines[2:end]
        f = split(line, '\t')
        length(f) == 7 || continue
        rows[String(f[1])] = (name=String(f[1]), molmass=parse(Float64,f[2])/1000,
            numseg=parse(Float64,f[3]), segdiam=parse(Float64,f[4]),
            segenerg=parse(Float64,f[5]), Tmin_K=parse(Float64,f[6]),
            Tmax_K=parse(Float64,f[7]), ref="Gross & Sadowski 2001, Table 2")
    end
    requested = [strip(String(s)) for s in q.species]
    all(s -> haskey(rows, s), requested) ||
        throw(ArgumentError("unknown Gross 2001 Table 2 name"))
    return (species_prop=[rows[s] for s in requested], converged=true)
end

function alkane_parameters(q::NamedTuple)
    masses = Float64.(collect(q.molar_mass_g_mol))
    all(t -> isfinite(t) && t >= 16.043, masses) ||
        throw(ArgumentError("Appendix B correlation requires M >= 16.043 g/mol"))
    u = (masses .- 16.043) ./ masses
    v = (masses .- 2*16.043) ./ masses
    sig = 3.7039 .- 0.3226 .* u .+ 0.6907 .* u .* v
    ratio = 0.06233 .- 0.02236 .* u .- 0.01563 .* u .* v
    energy = 150.03 .+ 80.68 .* u .+ 38.96 .* u .* v
    return (segdiam=sig, numseg=masses .* ratio, segenerg=energy,
            m_over_M_mol_g=ratio, converged=true)
end