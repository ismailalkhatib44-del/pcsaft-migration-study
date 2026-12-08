module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop, interaction_parameters
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho
export alphaV, cp_solid, cp0_idealgas_joback, cpcv_ssound
export univ_cst, intext_linear, resol_sys2x2
export pcsaft_demo, binary_N2CH4_demo, binary_diagram, write_diagram
export R, N_A, kB, Navo, R_gas, angstrom_meter, onebar_in_Pa, onekgm3_in_gcm3

const R = 8.31446261815324
const N_A = 6.02214076e23
const kB = 1.3806488e-23
const Navo = 6.0221413e23
const R_gas = 8.3144621
const angstrom_meter = 1.0e-10
const onebar_in_Pa = 1.0e5
const onekgm3_in_gcm3 = 1.0e-3
const ETA_MAX = Float64(pi / (3 * sqrt(2.0)))
const CS_STEP = 1.0e-20

struct CalculationFailure <: Exception
    message::String
end

Base.showerror(io::IO, e::CalculationFailure) = print(io, e.message)

_fail(message) = throw(CalculationFailure(String(message)))
_require(ok, message) = ok || throw(ArgumentError(String(message)))

function _attempt(f)
    try
        return f()
    catch err
        if err isa CalculationFailure
            return (converged=false, message=err.message)
        end
        rethrow()
    end
end

function _positive(value, label)
    _require(value isa Real, "$label must be a real number")
    v = Float64(value)
    _require(isfinite(v) && v > 0, "$label must be finite and positive")
    return v
end

function _vec(v, label)
    _require(v isa AbstractVector || v isa Tuple, "$label must be a vector")
    _require(all(t -> t isa Real, v), "$label must contain real numbers")
    w = Float64[t for t in v]
    _require(all(isfinite, w), "$label must contain finite values")
    return w
end

function _composition(x, n; normalized=true)
    v = _vec(x, "x")
    _require(length(v) == n && n > 0, "inconsistent composition length")
    _require(all(t -> t >= 0, v) && sum(v) > 0, "invalid mole fractions")
    if normalized
        _require(abs(sum(v) - 1.0) <= 1.0e-10, "mole fractions must sum to one")
        v ./= sum(v)
    end
    return v
end

function _phase(p; stable=true)
    s = lowercase(strip(string(p)))
    s == "l" && return "liquid"
    s == "v" && return "vapor"
    s in ("liquid", "vapor") && return s
    stable && s == "stable" && return s
    throw(ArgumentError("invalid phase $p"))
end

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    kij::Matrix{Float64}
    na::Float64
    rp::Float64
    ra::Float64
end

function _model(m, sigma, epsilon, mass, kij; native=false)
    a = _vec(m, "m")
    s = _vec(sigma, "sigma_A")
    e = _vec(epsilon, "epsilon_K")
    w = _vec(mass, "molar_mass_g_mol")
    n = length(a)
    _require(n > 0 && length(s) == n && length(e) == n && length(w) == n,
             "component parameter vectors must have the same nonzero length")
    for v in (a, s, e, w)
        _require(all(t -> t > 0, v), "component parameters must be positive")
    end
    _require(kij isa AbstractMatrix && size(kij) == (n, n), "kij must be an n by n matrix")
    _require(all(t -> t isa Real, kij), "kij must contain real numbers")
    k = Matrix{Float64}(kij)
    _require(all(isfinite, k), "nonfinite interaction parameter")
    for i in 1:n
        _require(abs(k[i,i]) <= 1e-14, "kij must have zero diagonal")
        k[i,i] = 0.0
        for j in 1:i-1
            _require(isapprox(k[i,j], k[j,i]; atol=1e-13, rtol=1e-13),
                     "kij must be symmetric")
            k[i,j] = k[j,i] = (k[i,j] + k[j,i]) / 2
        end
    end
    return Model(a, s, e, w, k, native ? Navo : N_A,
                 native ? kB*Navo : R, native ? R_gas : R)
end

_mass(model, x) = sum(model.mass .* x) / 1000.0

include("eos.jl")
include("roots.jl")
include("bubble.jl")
include("database.jl")
include("thermal.jl")
include("native.jl")
include("examples.jl")

end