module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = 0.74048

include("derivatives.jl")
include("helmholtz.jl")
include("equilibrium.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous non-associating PC-SAFT at fixed molar density.
The zero-density limit is supported. Negative calculated pressures and
mechanically unstable states are permitted by this fixed-density interface.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, parameters = validate_parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = nonnegative_scalar(rho_mol_m3, "molar density")
    prepared = prepare(T, xx, parameters)
    eta = rho * prepared.beta
    check_packing(eta)
    q = density_quantities(eta, prepared)
    pressure = rho * R * T * q.Z
    all(isfinite, (pressure, q.Z, q.alpha)) ||
        throw(ErrorException("Nonfinite PC-SAFT evaluation."))
    return (
        P_Pa = pressure,
        Z = q.Z,
        Ares_J_mol = R * T * q.alpha,
        rho_mol_m3 = rho,
        packing_fraction = eta,
        dP_drho_T = R * T * q.slope,
        converged = true,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the density at prescribed temperature and positive pressure.
`phase` is "vapor", "liquid", or "stable". Vapor and liquid select the
lowest and highest mechanically stable density roots. Stable selects the
minimum molar Gibbs energy among homogeneous roots at the specified composition.

`Sres_J_mol_K` is the fixed-volume residual entropy used by the supplied
public reference. `Sres_PT_J_mol_K` additionally includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, parameters = validate_parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    P = positive_scalar(P_Pa, "pressure")
    masses = validate_masses(molar_mass_g_mol, length(xx))
    ph = lowercase(string(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid."))

    prepared = prepare(T, xx, parameters)
    boundaries = isotherm_boundaries(prepared)
    roots = density_roots(T, P, prepared, boundaries)
    isempty(roots) &&
        throw(ErrorException("No mechanically stable density root in the packing-fraction domain."))
    root = select_root(roots, ph)
    rho = root.rho
    lnphi = log_fugacity(T, rho, xx, parameters, root.alpha, root.Z)

    # Differentiate at fixed molar density and composition, not fixed pressure.
    thermal = prepare(Jet(T, 1.0, 0.0), xx, parameters)
    aT = alpha_eta(rho * thermal.beta, thermal)
    Ares = R * T * root.alpha
    Hres = R * T * (-T * aT.d1 + root.Z - 1.0)
    Sres = -R * (aT.v + T * aT.d1)
    Sres_PT = Sres + R * log(root.Z)
    Cvres = -R * (2.0 * T * aT.d1 + T^2 * aT.d2)
    Pcalc = rho * R * T * root.Z
    residual = abs(Pcalc - P) / P
    finite = all(isfinite, (rho, root.Z, Ares, Hres, Sres, Sres_PT, Cvres)) &&
             all(isfinite, lnphi)

    return (
        T_K = T,
        P_Pa = Pcalc,
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = rho * sum(xx .* masses) / 1000.0,
        Z = root.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        Sres_PT_J_mol_K = Sres_PT,
        Gres_J_mol = R * T * gibbs_reduced(root),
        Cvres_J_mol_K = Cvres,
        lnphi = lnphi,
        mu_res_RT = lnphi .+ log(root.Z),
        packing_fraction = root.eta,
        dP_drho_T = R * T * root.slope,
        pressure_residual = residual,
        density_root_count = length(roots),
        converged = finite && residual <= 1.0e-7 + 1.0e-4 / P,
    )
end

end