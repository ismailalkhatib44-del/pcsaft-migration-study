module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const PACKING_FACTOR = (pi / 6.0) * NA * ANGSTROM3
const MAX_ETA = pi / (3.0 * sqrt(2.0))

include("derivatives.jl")
include("model.jl")
include("density.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT equation at specified
temperature and molar density. The pressure is in Pa, and the residual
molar Helmholtz energy is in J/mol. The function also evaluates the
analytical continuation through mechanically unstable density regions.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    c = _positive(rho_mol_m3, "molar density")
    composition, model = _model(x, m, sigma_A, epsilon_K, kij)
    iso = _isotherm(T, composition, model)
    eta = c * iso.D
    _check_packing(eta)
    a = _energy(iso, _radial(eta))
    Z = 1.0 + a.r
    P = c * R * T * Z
    A = R * T * a.v
    all(isfinite, (P, Z, A)) ||
        throw(ErrorException("Nonfinite PC-SAFT pressure or Helmholtz energy"))
    return (P_Pa=P, Z=Z, Ares_J_mol=A, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol,
                   kij, phase)

Solve the homogeneous pressure equation. `phase` selects the lowest-density
mechanically stable root ("vapor"), highest-density root ("liquid"), or
minimum homogeneous Gibbs energy root ("stable").

`Sres_J_mol_K` uses the ideal-gas reference at equal temperature and
molar density. `Sres_TP_J_mol_K` uses equal temperature and pressure.
`lnphi` contains natural logarithms of fugacity coefficients.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    composition, model = _model(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(composition))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    iso = _isotherm(T, composition, model)
    c = _density(iso, P / (R * T), phase)
    eta = c * iso.D
    _check_packing(eta)

    # One differentiation carries the density and independent
    # binary composition derivatives at constant temperature.
    active = _isotherm(T, _active_composition(composition), model)
    a = _energy(active, _radial(c) * active.D)

    # Reuse the radial direction for a relative temperature perturbation.
    # Molar density remains fixed, including in the packing fraction.
    thermal = _isotherm(_radial(T), composition, model)
    at = _energy(thermal, c * thermal.D)
    TaT = at.r

    Zcalc = 1.0 + a.r
    Z = P / (c * R * T)
    isfinite(Z) && Z > 0.0 ||
        throw(ErrorException("Invalid compressibility at the density root"))
    abs(Zcalc - Z) <= 5.0e-11 * max(1.0, abs(Z)) ||
        throw(ErrorException("The density root failed the pressure residual check"))

    # Use the specified pressure in log(Z) to avoid cancellation at
    # low-pressure liquid roots.
    logZ = log(Z)
    mu = _chemical_potentials(a, composition)
    lnphi = [u - logZ for u in mu]

    A = R * T * a.v
    H = R * T * (a.r - TaT)
    S = -R * (a.v + TaT)
    STP = S + R * logZ
    mass = sum(composition[i] * masses[i] for i in eachindex(composition))
    rho_mass = c * mass * 1.0e-3

    all(isfinite, (c, Z, A, H, S, STP, rho_mass)) && all(isfinite, lnphi) ||
        throw(ErrorException("Nonfinite homogeneous-state result"))

    return (rho_mol_m3=c, rho_kg_m3=rho_mass, Z=Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=STP, lnphi=lnphi, converged=true)
end

end