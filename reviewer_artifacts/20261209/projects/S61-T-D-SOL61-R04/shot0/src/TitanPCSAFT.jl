module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = R_GAS / AVOGADRO
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_HI = ETA_MAX * (1.0 - 1e-10)

struct _Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(name, value)
    value isa Real || throw(ArgumentError("$name must be a real number."))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and strictly positive."))
    return v
end

function _vector(name, values)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector."))
    result = Vector{Float64}(undef, length(values))
    for i in eachindex(result)
        values[i] isa Real ||
            throw(ArgumentError("$name must contain real numbers."))
        result[i] = Float64(values[i])
        isfinite(result[i]) ||
            throw(ArgumentError("$name must contain finite numbers."))
    end
    return result
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive("Temperature", T)
    composition = _vector("Composition", x)
    n = length(composition)
    n in (1, 2) ||
        throw(ArgumentError("Only one- and two-component systems are supported."))
    all(v -> v >= 0.0, composition) ||
        throw(ArgumentError("Mole fractions must be nonnegative."))
    total = sum(composition)
    isfinite(total) && total > 0.0 && abs(total - 1.0) <= 1e-10 ||
        throw(ArgumentError("Mole fractions must sum to one within 1e-10."))
    composition ./= total

    segments = _vector("m", m)
    diameters = _vector("sigma_A", sigma)
    energies = _vector("epsilon_K", epsilon)
    length(segments) == n && length(diameters) == n && length(energies) == n ||
        throw(ArgumentError("Component parameter vectors must match the composition."))
    all(v -> v > 0.0, segments) ||
        throw(ArgumentError("Segment numbers must be strictly positive."))
    all(v -> v > 0.0, diameters) ||
        throw(ArgumentError("Segment diameters must be strictly positive."))
    all(v -> v > 0.0, energies) ||
        throw(ArgumentError("Segment energies must be strictly positive."))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix."))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)."))
    interactions = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        kij[i, j] isa Real ||
            throw(ArgumentError("kij must contain real numbers."))
        interactions[i, j] = Float64(kij[i, j])
        isfinite(interactions[i, j]) ||
            throw(ArgumentError("kij must contain finite numbers."))
    end
    for i in 1:n
        abs(interactions[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal."))
        interactions[i, i] = 0.0
        for j in (i + 1):n
            isapprox(interactions[i, j], interactions[j, i];
                     atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric."))
            v = 0.5 * interactions[i, j] + 0.5 * interactions[j, i]
            interactions[i, j] = v
            interactions[j, i] = v
        end
    end
    parameters = _Parameters(segments, diameters, energies, interactions)
    return temperature, composition, parameters
end

function _masses(values, n)
    masses = _vector("molar_mass_g_mol", values)
    length(masses) == n ||
        throw(ArgumentError("Molar masses must match the composition."))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("Molar masses must be strictly positive."))
    return masses
end

_numerical_error(err) =
    err isa DomainError || err isa ErrorException || err isa OverflowError

include("differentials.jl")
include("helmholtz.jl")
include("roots.jl")
include("bubble.jl")

function _state_failure(n, phase, message)
    return (
        rho_mol_m3=NaN,
        rho_kg_m3=NaN,
        P_Pa=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN,
        Gres_J_mol=NaN,
        lnphi=fill(NaN, n),
        mures_over_RT=fill(NaN, n),
        eta=NaN,
        dp_drho_Pa_m3_mol=NaN,
        phase=String(phase),
        converged=false,
        message=message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density.
Temperature is in K, density in mol/m^3, and segment diameter in angstrom.
Calculated negative pressure or negative stiffness is retained as an EOS
evaluation; `mechanically_stable` distinguishes such states.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, composition, parameters =
        _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _positive("Molar density", rho_mol_m3)
    ctx = _prepare(T, composition, parameters)
    state = _core(ctx, rho)
    A = R_GAS * T * state.a.v
    isfinite(A) || error("Non-finite molar Helmholtz energy.")
    return (
        P_Pa=state.P,
        Z=state.Z,
        Ares_J_mol=A,
        rho_mol_m3=rho,
        eta=state.eta,
        dp_drho_Pa_m3_mol=state.dpdrho,
        mechanically_stable=state.dpdrho > 0.0 && state.P > 0.0,
        converged=true,
        message="",
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "vapor", "liquid", or "stable".
The stable choice minimizes homogeneous Gibbs energy among pressure roots
at the supplied composition; it does not perform a composition-changing flash.

`Sres_J_mol_K` is the fixed-density residual entropy used by the supplied
public table. `Sres_PT_J_mol_K` additionally includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, composition, parameters =
        _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive("Pressure", P_Pa)
    masses = _masses(molar_mass_g_mol, length(composition))
    phase isa AbstractString &&
        phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\"."))

    try
        ctx = _prepare(T, composition, parameters)
        densities = _pressure_roots(ctx, P)
        isempty(densities) &&
            return _state_failure(length(composition), phase,
                                  "No converged mechanically stable pressure root.")
        selected = if phase == "vapor"
            _properties(ctx, first(densities), masses)
        elseif phase == "liquid"
            _properties(ctx, last(densities), masses)
        else
            candidates = [_properties(ctx, rho, masses) for rho in densities]
            best = 1
            for i in 2:length(candidates)
                if candidates[i].Gres_J_mol < candidates[best].Gres_J_mol
                    best = i
                end
            end
            candidates[best]
        end
        return merge(selected, (phase=String(phase),))
    catch err
        _numerical_error(err) || rethrow()
        return _state_failure(length(composition), phase, sprint(showerror, err))
    end
end

end