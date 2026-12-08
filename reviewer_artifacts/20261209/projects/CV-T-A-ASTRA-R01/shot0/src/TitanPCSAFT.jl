module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, NA, ConvergenceError

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1e-30
const ETA_MAX = 0.74048
const COMPLEX_STEP = 1e-20

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(collect(v))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite values"))
    return result
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    result = Float64(value)
    (isfinite(result) && result > 0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return result
end

function _prepare(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature")
    composition = _vector(x, "x")
    n = length(composition)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    all(t -> t >= 0, composition) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(composition)
    (total > 0 && abs(total - 1) <= 1e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= total

    segments = _vector(m, "m")
    diameters = _vector(sigma, "sigma_A")
    energies = _vector(epsilon, "epsilon_K")
    for (name, values) in (("m", segments), ("sigma_A", diameters),
                           ("epsilon_K", energies))
        length(values) == n ||
            throw(ArgumentError("$name has an incompatible length"))
        all(t -> t > 0, values) ||
            throw(ArgumentError("$name must be positive"))
    end

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have size ($n, $n)"))
    all(t -> t isa Real, kij) || throw(ArgumentError("kij must be real"))
    interactions = Matrix{Float64}(kij)
    all(isfinite, interactions) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(interactions[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        interactions[i, i] = 0.0
        for j in (i + 1):n
            abs(interactions[i, j] - interactions[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            mean_value = (interactions[i, j] + interactions[j, i]) / 2
            interactions[i, j] = mean_value
            interactions[j, i] = mean_value
        end
    end
    return temperature, composition,
           Parameters(segments, diameters, energies, interactions)
end

function _masses(masses, n)
    values = _vector(masses, "molar_mass_g_mol")
    length(values) == n || throw(ArgumentError("molar mass length mismatch"))
    all(t -> t > 0, values) || throw(ArgumentError("molar masses must be positive"))
    return values
end

include("helmholtz.jl")
include("density.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT EOS at fixed molar density.
Density may be zero, giving the ideal-gas limiting result. A negative calculated
pressure is an EOS result, not a positive-pressure equilibrium state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, composition, parameters = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0) ||
        throw(ArgumentError("density must be finite and nonnegative"))
    context = _context(T, composition, parameters)
    eta = rho * context.volume_factor
    eta < ETA_MAX || throw(DomainError(eta, "packing fraction exceeds model domain"))
    values = _core(rho, context)
    pressure = rho * R * T * values.Z
    all(isfinite, (pressure, values.Z, values.a)) ||
        throw(ConvergenceError("Nonfinite fixed-density EOS result"))
    return (P_Pa=pressure, Z=values.Z, Ares_J_mol=R*T*values.a,
            rho_mol_m3=rho, eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol,
                   kij, phase)

Select the lowest-density mechanically stable root for "vapor", the highest
for "liquid", or the minimum homogeneous Gibbs-energy root for "stable".
Sres_J_mol_K is the entropy departure at equal T and density, matching the
supplied public reference. Sres_PT_J_mol_K additionally supplies the departure
at equal T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, composition, parameters = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(composition))
    selector = lowercase(string(phase))
    selector in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    context = _context(T, composition, parameters)
    roots = _density_roots(context, P)
    if selector == "vapor"
        rho = first(roots)
    elseif selector == "liquid"
        rho = last(roots)
    else
        gibbs = map(roots) do density
            values = _core(density, context)
            values.a + values.Z - 1 - log(values.Z)
        end
        rho = roots[argmin(gibbs)]
    end

    values = _core(rho, context)
    lnphi = _lnphi(rho, context, values)
    temperature_context = _context(complex(T, COMPLEX_STEP), composition, parameters)
    da_dT = imag(_core(rho, temperature_context).a) / COMPLEX_STEP
    Ares = R * T * values.a
    Hres = R * T * (-T*da_dT + values.Z - 1)
    Sres = -R * (values.a + T*da_dT)
    Sres_PT = Sres + R*log(values.Z)
    pressure = rho * R * T * values.Z
    all(isfinite, (rho, values.Z, Ares, Hres, Sres, Sres_PT)) &&
        all(isfinite, lnphi) ||
        throw(ConvergenceError("Nonfinite homogeneous-state result"))

    return (rho_mol_m3=rho,
            rho_kg_m3=rho*sum(composition .* masses)/1000,
            Z=values.Z, Ares_J_mol=Ares, Hres_J_mol=Hres,
            Sres_J_mol_K=Sres, Sres_PT_J_mol_K=Sres_PT,
            Gres_J_mol=R*T*(values.a + values.Z - 1 - log(values.Z)),
            lnphi=lnphi, phi=exp.(lnphi),
            mu_res_over_RT=lnphi .+ log(values.Z),
            P_Pa=pressure, T_K=T, x=copy(composition),
            eta=values.eta, density_roots_mol_m3=roots,
            pressure_residual=(pressure-P)/P,
            phase=selector, converged=true)
end

end