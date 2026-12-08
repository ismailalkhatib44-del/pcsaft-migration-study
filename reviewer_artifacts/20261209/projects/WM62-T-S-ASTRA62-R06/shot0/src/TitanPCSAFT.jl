module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop, interaction_parameters
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho
export alphaV, cp_solid, cp0_idealgas_joback, cpcv_ssound
export univ_cst, intext_linear, resol_sys2x2
export binary_bubble, binary_N2CH4_demo, pcsaft_demo
export R

const R = 8.31446261815324
const NA = 6.02214076e23
const Navo = 6.0221413e23
const kB = 1.3806488e-23
const R_gas = 8.3144621
const angstrom_meter = 1.0e-10
const onebar_in_Pa = 1.0e5
const onekgm3_in_gcm3 = 1.0e-3
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const CS_STEP = 1.0e-20

struct CalculationError <: Exception
    message::String
end

Base.showerror(io::IO, e::CalculationError) = print(io, e.message)
_fail(s) = throw(CalculationError(String(s)))
_require(condition, s) = condition || throw(ArgumentError(String(s)))

function _guard(f)
    try
        return f()
    catch err
        if err isa CalculationError
            return (converged=false, message=err.message)
        end
        rethrow()
    end
end

function _positive(v, name)
    _require(v isa Real, "$name must be a real number")
    z = Float64(v)
    _require(isfinite(z) && z > 0, "$name must be finite and positive")
    return z
end

function _vector(v, name)
    _require(v isa AbstractVector || v isa Tuple, "$name must be a vector")
    _require(all(t -> t isa Real, v), "$name requires real elements")
    a = Float64[t for t in v]
    _require(all(isfinite, a), "$name contains a nonfinite value")
    return a
end

function _composition(x, n)
    a = _vector(x, "x")
    _require(n > 0 && length(a) == n, "composition length does not match species")
    _require(all(t -> 0 <= t <= 1, a), "mole fractions must be between zero and one")
    s = sum(a)
    _require(abs(s - 1.0) <= 1.0e-8, "mole fractions must sum to one")
    return a ./ s
end

function _phase(phase; stable=true)
    _require(phase isa AbstractString || phase isa Symbol, "phase must be a string")
    s = lowercase(strip(String(phase)))
    s == "l" && return "liquid"
    s == "v" && return "vapor"
    s in ("liquid", "vapor") && return s
    stable && s == "stable" && return s
    throw(ArgumentError(stable ? "phase must be liquid, vapor or stable" :
                                 "phase must be liquid or vapor"))
end

function _matrix(kij, n)
    _require(kij isa AbstractMatrix && size(kij) == (n,n),
             "kij must be a square matrix matching the composition")
    _require(all(t -> t isa Real, kij), "kij requires real elements")
    k = Matrix{Float64}(kij)
    _require(all(isfinite,k), "kij contains a nonfinite value")
    for i in 1:n
        _require(abs(k[i,i]) <= 1e-12, "kij diagonal must be zero")
        k[i,i] = 0.0
        for j in 1:i-1
            _require(abs(k[i,j]-k[j,i]) <= 1e-12, "kij must be symmetric")
            k[i,j] = k[j,i] = (k[i,j]+k[j,i])/2
        end
    end
    return k
end

function _model(m, sigma_A, epsilon_K, mass_g, kij; native=false)
    mm = _vector(m,"m")
    ss = _vector(sigma_A,"sigma_A")
    ee = _vector(epsilon_K,"epsilon_K")
    masses = _vector(mass_g,"molar_mass_g_mol")
    n = length(mm)
    _require(n > 0 && length(ss) == n && length(ee) == n && length(masses) == n,
             "component parameter lengths disagree or are empty")
    for a in (mm,ss,ee,masses)
        _require(all(t -> t > 0, a), "segment parameters and molar masses must be positive")
    end
    k = _matrix(kij,n)
    na = (native ? Navo : NA) * angstrom_meter^3
    rp = native ? kB*Navo : R
    ra = native ? R_gas : R
    return (m=mm, s=ss, e=ee, mass=masses ./ 1000, k=k, na=na, rp=rp, ra=ra)
end

include("core.jl")
include("equilibrium.jl")
include("database.jl")
include("native.jl")
include("heat.jl")
include("examples.jl")

end