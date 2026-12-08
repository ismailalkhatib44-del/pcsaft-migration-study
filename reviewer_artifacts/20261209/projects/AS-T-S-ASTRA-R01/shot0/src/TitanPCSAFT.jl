module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, CalculationError

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = R / AVOGADRO
# Multiplying mol/m^3 by this constant gives molecules/angstrom^3.
const NUMBER_PER_MOLAR_DENSITY = AVOGADRO * 1.0e-30
const ETA_MAX = pi / (3 * sqrt(2.0))
const ETA_LIMIT = prevfloat(ETA_MAX)

struct CalculationError <: Exception
    message::String
end
Base.showerror(io::IO, e::CalculationError) = print(io, e.message)

include("eos.jl")
include("roots.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT equation at specified molar density.
Density may be zero, giving the exact ideal-gas zero-density limit.
Negative calculated pressures are retained for homogeneous-state analysis.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _nonnegative(rho_mol_m3, "molar density")
    parameters = _parameters(m, sigma_A, epsilon_K, kij)
    composition = _composition(x, length(parameters.m))
    kernel = _kernel(T, composition, parameters)
    number_density = rho * NUMBER_PER_MOLAR_DENSITY
    _check_density(kernel, number_density)
    z = _zfactor(kernel, number_density)
    a = _ares(kernel, number_density)
    pressure = rho * R * T * z
    all(isfinite, (z, a, pressure)) ||
        throw(CalculationError("Nonfinite fixed-density PC-SAFT result."))
    return (
        P_Pa = pressure,
        Z = z,
        Ares_J_mol = R * T * a,
        converged = true,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects the minimum Gibbs energy among stable roots at fixed composition.

`Sres_J_mol_K` is relative to ideal gas at the same temperature and density,
matching the supplied public reference table. `Sres_PT_J_mol_K` is the
same-temperature, same-pressure entropy departure of Gross and Sadowski A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    pressure = _positive(P_Pa, "pressure")
    parameters = _parameters(m, sigma_A, epsilon_K, kij)
    composition = _composition(x, length(parameters.m))
    masses = _masses(molar_mass_g_mol, length(parameters.m))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\"."))
    selected_phase = lowercase(String(phase))
    selected_phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\"."))

    kernel = _kernel(T, composition, parameters)
    branches = _branches(kernel)
    eta = _select_eta(kernel, pressure, selected_phase, branches)
    number_density = eta / kernel.c[4]
    rho = number_density / NUMBER_PER_MOLAR_DENSITY
    chemical = _chemical(kernel, number_density, composition, parameters)

    # Differentiate the REDUCED Helmholtz energy at FIXED number density.
    # The supplied kij matrix is temperature independent.
    step = 1.0e-20 * T
    temperature_kernel = _kernel(complex(T, step), composition, parameters)
    a_T = imag(_ares(temperature_kernel, number_density)) / step
    enthalpy = R * T * (-T * a_T + chemical.Z - 1)
    entropy_tv = R * (-T * a_T - chemical.a)
    entropy_pt = entropy_tv + R * log(chemical.Z)
    helmholtz = R * T * chemical.a
    actual_pressure = rho * R * T * chemical.Z

    all(isfinite, (rho, enthalpy, entropy_tv, entropy_pt, helmholtz)) ||
        throw(CalculationError("Nonfinite homogeneous-state property."))
    abs(actual_pressure - pressure) <= max(1.0e-4, 3.0e-8 * pressure) ||
        throw(CalculationError("Density solve did not reproduce the requested pressure."))

    mean_mass = sum(composition .* masses) * 1.0e-3
    return (
        rho_mol_m3 = rho,
        rho_kg_m3 = rho * mean_mass,
        Z = chemical.Z,
        Ares_J_mol = helmholtz,
        Hres_J_mol = enthalpy,
        Sres_J_mol_K = entropy_tv,
        Sres_TV_J_mol_K = entropy_tv,
        Sres_PT_J_mol_K = entropy_pt,
        Gres_J_mol = R * T * (chemical.a + chemical.Z - 1 - log(chemical.Z)),
        lnphi = chemical.lnphi,
        mu_res_over_RT = chemical.mu,
        P_Pa = actual_pressure,
        eta = eta,
        phase = selected_phase,
        converged = true,
    )
end

end