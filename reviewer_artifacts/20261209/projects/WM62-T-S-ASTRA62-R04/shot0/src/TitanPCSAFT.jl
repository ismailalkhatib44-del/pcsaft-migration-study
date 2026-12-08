module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop, interaction_parameters
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho
export alphaV, cp_solid, cp0_idealgas_joback, cpcv_ssound
export intext_linear, univ_cst, resol_sys2x2
export binary_N2CH4_demo, binary_bubble, pcsaft_demo
export write_binary_diagram, display_compil_numpres, alkane_parameters
export R, N_A, kB, Navo, R_gas, angstrom_meter, onebar_in_Pa, onekgm3_in_gcm3

# Explicit-parameter interface constants.
const R = 8.31446261815324
const N_A = 6.02214076e23

# Constants used by the original named-species routines.
const kB = 1.3806488e-23
const Navo = 6.0221413e23
const R_gas = 8.3144621
const angstrom_meter = 1.0e-10
const onebar_in_Pa = 1.0e5
const onekgm3_in_gcm3 = 1.0e-3
const ETA_MAX = pi / (3 * sqrt(2.0))
const CS = 1.0e-22

struct SolveFailure <: Exception
    message::String
end

Base.showerror(io::IO, e::SolveFailure) = print(io, e.message)

function _safe(fn)
    try
        return fn()
    catch err
        if err isa SolveFailure
            return (converged=false, message=err.message)
        end
        rethrow()
    end
end

_require(ok, msg) = ok || throw(ArgumentError(msg))

function _positive(v, name)
    _require(v isa Real && isfinite(v) && v > 0, "$name must be finite and positive")
    u = Float64(v)
    _require(isfinite(u) && u > 0, "$name is outside the Float64 range")
    return u
end

function _vec(v, name)
    _require(v isa AbstractVector || v isa Tuple, "$name must be a vector")
    _require(all(t -> t isa Real && isfinite(t), v), "$name must contain finite real numbers")
    w = Float64.(collect(v))
    _require(all(isfinite, w), "$name is outside the Float64 range")
    return w
end

function _composition(x, n)
    z = _vec(x, "x")
    _require(n > 0 && length(z) == n, "composition and component count must agree")
    _require(all(t -> 0.0 <= t <= 1.0, z), "mole fractions must be between zero and one")
    s = sum(z)
    _require(abs(s - 1.0) <= 1e-9, "mole fractions must sum to one")
    return z ./ s
end

function _matrix(k, n, name)
    _require(k isa AbstractMatrix && size(k) == (n,n), "$name must be an n by n matrix")
    _require(all(t -> t isa Real && isfinite(t), k), "$name must be finite and real")
    a = Matrix{Float64}(k)
    _require(all(isfinite, a), "$name is outside the Float64 range")
    for i in 1:n
        _require(abs(a[i,i]) <= 1e-14, "$name must have zero diagonal")
        a[i,i] = 0.0
        for j in 1:i-1
            _require(isapprox(a[i,j], a[j,i]; atol=1e-13, rtol=1e-13),
                     "$name must be symmetric")
            a[i,j] = a[j,i] = (a[i,j] + a[j,i]) / 2
        end
    end
    return a
end

function _phase(p)
    _require(p isa AbstractString, "phase must be a string")
    s = lowercase(strip(p))
    s == "l" && return "liquid"
    s == "v" && return "vapor"
    _require(s in ("liquid","vapor","stable"), "phase must be liquid, vapor or stable")
    return String(s)
end

include("eos.jl")
include("bubble.jl")
include("database.jl")
include("capacities.jl")
include("native.jl")
include("examples.jl")

end