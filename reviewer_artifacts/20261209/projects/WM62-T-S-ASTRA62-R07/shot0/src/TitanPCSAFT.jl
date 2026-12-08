module TitanPCSAFT

using LinearAlgebra
using Printf

export evaluate_state, evaluate_pressure, bubble_point,
       read_database_pcsaft, extract_species_prop, interaction_parameters,
       pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta,
       Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho,
       alphaV, cp_solid, cp0_idealgas_joback, cpcv_ssound,
       intext_linear, univ_cst, resol_sys2x2, pcsaft_demo,
       binary_N2CH4_demo, binary_diagram, write_binary_diagram,
       cordier_database, display_compil_numpres, concapath

const R = 8.31446261815324
const NA = 6.02214076e23
const kB = 1.3806488e-23
const Navo = 6.0221413e23
const R_gas = 8.3144621
const angstrom_meter = 1.0e-10
const onebar_in_Pa = 1.0e5
const onekgm3_in_gcm3 = 1.0e-3
const ETA_MAX = pi / (3 * sqrt(2.0))

struct Units
    number::Float64
    pressure::Float64
    energy::Float64
end

const SI = Units(NA * 1e-30, R, R)
const TITAN = Units(Navo * 1e-30, kB * Navo, R_gas)

struct SolveError <: Exception
    message::String
end
Base.showerror(io::IO, e::SolveError) = print(io, e.message)

function _guard(f)
    try
        return f()
    catch err
        if err isa SolveError
            return (converged=false, message=err.message)
        end
        rethrow()
    end
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    z = Float64(v)
    isfinite(z) && z > 0 || throw(ArgumentError("$label must be finite and positive"))
    return z
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real, v) || throw(ArgumentError("$label must be real"))
    a = Float64[t for t in v]
    all(isfinite, a) || throw(ArgumentError("$label must be finite"))
    return a
end

function _composition(x, n; normalized=true)
    a = _vector(x, "x")
    length(a) == n && n > 0 || throw(ArgumentError("invalid composition length"))
    all(t -> t >= 0, a) || throw(ArgumentError("negative mole fraction"))
    s = sum(a)
    isfinite(s) && s > 0 || throw(ArgumentError("empty composition"))
    if normalized
        abs(s - 1) <= 1e-10 || throw(ArgumentError("mole fractions must sum to one"))
        a ./= s
    end
    return a
end

function _matrix(kij, n)
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n,n) || throw(ArgumentError("kij must be n by n"))
    all(t -> t isa Real && isfinite(t), kij) ||
        throw(ArgumentError("kij must be finite and real"))
    k = Matrix{Float64}(kij)
    for i in 1:n
        k[i,i] == 0 || throw(ArgumentError("kij diagonal must be zero"))
        for j in 1:i-1
            abs(k[i,j]-k[j,i]) <= 1e-13 ||
                throw(ArgumentError("kij must be symmetric"))
            k[i,j] = k[j,i] = (k[i,j]+k[j,i])/2
        end
    end
    return k
end

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    a::Matrix{Float64}
    b::Matrix{Float64}
    units::Units
end

function _parameters(m, sigma, epsilon, mass, kij;
                     b=nothing, units=SI, mass_in_kg=false)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n > 0 && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("inconsistent component parameter lengths"))
    all(>(0), mm) && all(>(0), ss) && all(>(0), ee) ||
        throw(ArgumentError("segment parameters must be positive"))
    if mass === nothing
        mw = Float64[]
    else
        mw = _vector(mass, "molar mass")
        length(mw) == n && all(>(0),mw) ||
            throw(ArgumentError("invalid molar masses"))
        mass_in_kg || (mw ./= 1000)
    end
    ka = _matrix(kij,n)
    kb = b === nothing ? zeros(n,n) : _matrix(b,n)
    return Parameters(mm,ss,ee,mw,ka,kb,units)
end

function _phase(phase; stable=true)
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    s = lowercase(strip(phase))
    s in ("l","liquid") && return :liquid
    s in ("v","vapor","vapour") && return :vapor
    stable && s == "stable" && return :stable
    throw(ArgumentError("invalid phase $phase"))
end

include("eos.jl")
include("equilibrium.jl")
include("database.jl")
include("calorics.jl")
include("native.jl")
include("examples.jl")

end