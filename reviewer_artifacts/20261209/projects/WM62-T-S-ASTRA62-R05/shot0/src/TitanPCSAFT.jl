module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop, interaction_parameters
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho, alphaV
export cp_solid, cp0_idealgas_joback, cpcv_ssound, intext_linear, univ_cst
export binary_N2CH4_demo, binary_diagram, write_binary_diagram, pcsaft_demo
export resol_sys2x2, display_compil_numpres, concapath, alkane_parameters

const R = 8.31446261815324
const NA = 6.02214076e23
const kB = 1.3806488e-23
const Navo = 6.0221413e23
const R_gas = 8.3144621
const angstrom_meter = 1e-10
const onebar_in_Pa = 1e5
const onekgm3_in_gcm3 = 1e-3
const SI = (Rpressure=R, Renergy=R, number=NA*1e-30)
const TITAN = (Rpressure=kB*Navo, Renergy=R_gas, number=Navo*1e-30)
const ETA_MAX = pi/(3*sqrt(2.0))
const STEP = 1e-20

struct NoSolution <: Exception
    message::String
end

Base.showerror(io::IO, e::NoSolution) = print(io, e.message)

function guarded(f)
    try
        return f()
    catch e
        if e isa NoSolution
            return (converged=false, reason=e.message)
        end
        rethrow()
    end
end

function positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    a = Float64(v)
    isfinite(a) && a > 0 || throw(ArgumentError("$name must be finite and positive"))
    return a
end

function vector64(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) || throw(ArgumentError("$name must contain real values"))
    a = Float64[t for t in v]
    all(isfinite, a) || throw(ArgumentError("$name contains a nonfinite value"))
    return a
end

function fractions(x, n)
    a = vector64(x, "x")
    length(a) == n && n > 0 || throw(ArgumentError("composition dimension mismatch"))
    all(t -> 0 <= t <= 1, a) || throw(ArgumentError("invalid mole fraction"))
    s = sum(a)
    abs(s-1) <= 1e-10 || throw(ArgumentError("mole fractions must sum to one"))
    return a ./ s
end

function phase_name(p)
    p isa AbstractString || throw(ArgumentError("phase must be a string"))
    p == "L" && return "liquid"
    p == "V" && return "vapor"
    p in ("stable","liquid","vapor") ||
        throw(ArgumentError("phase must be stable, liquid or vapor"))
    return String(p)
end

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    energy::Vector{Float64}
    mass::Vector{Float64}
    kij::Matrix{Float64}
end

function parameters(m, sigma, energy, mass, kij)
    a = vector64(m, "m")
    b = vector64(sigma, "sigma_A")
    c = vector64(energy, "epsilon_K")
    n = length(a)
    n > 0 && length(b) == n && length(c) == n ||
        throw(ArgumentError("component parameter dimensions disagree"))
    d = mass === nothing ? ones(n) : vector64(mass, "molar_mass_g_mol")
    length(d) == n || throw(ArgumentError("molar mass dimension mismatch"))
    for v in (a,b,c,d)
        all(t -> t > 0, v) || throw(ArgumentError("component parameters must be positive"))
    end
    if kij isa AbstractMatrix
        size(kij) == (n,n) || throw(ArgumentError("kij must be n by n"))
        all(t -> t isa Real, kij) || throw(ArgumentError("kij must be real"))
        K = Matrix{Float64}(kij)
    elseif (kij isa AbstractVector || kij isa Tuple) && length(kij) == n &&
           all(r -> (r isa AbstractVector || r isa Tuple) && length(r) == n, kij)
        K = [Float64(kij[i][j]) for i in 1:n, j in 1:n]
    else
        throw(ArgumentError("kij must be an n by n matrix"))
    end
    all(isfinite,K) || throw(ArgumentError("nonfinite interaction parameter"))
    for i in 1:n
        K[i,i] == 0 || throw(ArgumentError("kij diagonal must be zero"))
        for j in 1:i-1
            isapprox(K[i,j], K[j,i], rtol=1e-12, atol=1e-14) ||
                throw(ArgumentError("kij must be symmetric"))
            K[i,j] = K[j,i] = (K[i,j]+K[j,i])/2
        end
    end
    return Parameters(a,b,c,d,K)
end

include("eos.jl")
include("equilibrium.jl")
include("database.jl")
include("caloric.jl")
include("examples.jl")

end