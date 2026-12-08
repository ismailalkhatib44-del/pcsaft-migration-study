module ChainSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_CONVERSION = AVOGADRO * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

include("derivatives.jl")
include("model.jl")
include("density.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT equation at specified temperature,
molar density and composition. Return pressure in Pa, the full
compressibility factor and residual molar Helmholtz energy in J/mol.

A fixed-density evaluation can include a mechanically unstable state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _positive(rho_mol_m3, "molar density")
    fluid, composition = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _prepare(fluid, T, composition)
    eta = rho * c.vol
    _check_eta(eta)
    a = _density_energy(c, eta)
    Z = 1.0 + a.r
    P = rho * R * T * Z
    A = R * T * a.v
    all(isfinite, (P, Z, A)) ||
        error("Nonfinite fixed-density PC-SAFT result")
    return (P_Pa=P, Z=Z, Ares_J_mol=A, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous equation of state for a pure fluid or binary
mixture. The phase selector is "vapor", "liquid" or "stable".

Sres_J_mol_K uses the equal-temperature, equal-density ideal reference.
Sres_TP_J_mol_K uses the equal-temperature, equal-pressure reference.
Natural logarithms of fugacity coefficients are returned in lnphi.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    fluid, composition = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _positive_vector(molar_mass_g_mol, length(composition),
                              "molar masses")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))

    c = _prepare(fluid, T, composition)
    target = P / (R * T)
    rho = _select_density(c, target, phase)
    response = _response(_composition_model(fluid, T, composition), rho)
    Z = target / rho
    Z > 0.0 || error("Nonpositive compressibility at the pressure root")

    # The temperature seed is T, so the derivative is T*(da/dT)_rho,x.
    temperature_model = _prepare(fluid, Jet(T, 0.0, T), composition)
    at = _alpha(temperature_model, rho * temperature_model.vol).x

    a = response.a
    zres = Z - 1.0
    logZ = log(Z)
    g = a + zres - logZ
    lnphi = _lnphi(response, composition, Z)

    A = R * T * a
    H = R * T * (zres - at)
    S = -R * (a + at)
    Stp = S + R * logZ
    G = R * T * g
    mass_density = rho * sum(composition[i] * masses[i]
                             for i in eachindex(composition)) * 1.0e-3

    all(isfinite, (rho, Z, A, H, S, Stp, G, mass_density)) &&
        all(isfinite, lnphi) ||
        error("Nonfinite PC-SAFT state properties")

    return (rho_mol_m3=rho,
            rho_kg_m3=mass_density,
            Z=Z,
            Ares_J_mol=A,
            Hres_J_mol=H,
            Sres_J_mol_K=S,
            Sres_TP_J_mol_K=Stp,
            Gres_J_mol=G,
            lnphi=lnphi,
            converged=true)
end

end