module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = pi / (3 * sqrt(2.0))
const DERIVATIVE_STEP = 1.0e-20

include("core.jl")
include("density.jl")
include("equilibrium.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous non-associating PC-SAFT state at prescribed molar
density. Temperature is in K, density in mol/m³, and pressure in Pa.
The zero-density limit is supported. Negative calculated pressures are
permitted on the homogeneous EOS; they do not establish phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, composition, model = _parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("Molar density must be finite and nonnegative."))
    iso = _prepare(T, composition, model)
    eta = rho * iso.eta_per_rho
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "Packing fraction must be below pi/(3sqrt(2))."))
    q = _at_eta(iso, eta)
    P = rho * R * T * q.Z
    A = R * T * q.a
    ok = all(isfinite, (P, q.Z, A))
    return (P_Pa=P, Z=q.Z, Ares_J_mol=A, converged=ok,
            eta=eta, rho_mol_m3=rho,
            message=ok ? "Homogeneous EOS evaluated." : "Nonfinite EOS result.")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve for molar density and residual properties. Phase is "vapor",
"liquid", or "stable". Vapor/liquid select the lowest/highest mechanically
stable density root; stable minimizes molar Gibbs energy among those roots.

Sres_J_mol_K uses the fixed-temperature, fixed-density ideal-gas reference
of the supplied public table. Sres_TP_J_mol_K additionally includes R*log(Z)
and uses the ideal gas at the same temperature and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, composition, model = _parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(composition))
    P = _positive(P_Pa, "Pressure")
    phase isa AbstractString || phase isa Symbol ||
        throw(ArgumentError("Phase must be stable, vapor, or liquid."))
    selection = lowercase(string(phase))
    selection in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("Phase must be stable, vapor, or liquid."))

    iso = _prepare(T, composition, model)
    intervals = _stable_intervals(iso)
    roots = _density_roots(iso, P, intervals)
    isempty(roots) &&
        return _failed_state(length(composition), "No admissible density root.")

    index = 1
    if selection == "liquid"
        index = length(roots)
    elseif selection == "stable"
        gibbs = [_gibbs_reduced(iso, eta) for eta in roots]
        index = argmin(gibbs)
    end
    eta = roots[index]
    rho = eta / iso.eta_per_rho
    q = _at_eta(iso, eta)
    q.Z > 0 ||
        return _failed_state(length(composition), "Density root has nonpositive Z.")

    mu = _chemical_potential(T, rho, composition, model, iso)
    lnphi = mu .- log(q.Z)

    h = DERIVATIVE_STEP * max(T, 1.0)
    perturbed = _prepare(T + im * h, composition, model)
    da_dT = imag(_at_eta(perturbed, rho * perturbed.eta_per_rho).a) / h

    A = R * T * q.a
    U = -R * T^2 * da_dT
    H = U + R * T * (q.Z - 1)
    S_rho = -R * (q.a + T * da_dT)
    S_TP = S_rho + R * log(q.Z)
    G = R * T * (q.a + q.Z - 1 - log(q.Z))
    calculated_P = rho * R * T * q.Z
    pressure_error = abs(calculated_P - P)
    ok = pressure_error <= max(2.0e-5, 1.0e-8 * P) &&
         all(isfinite, (rho, q.Z, A, H, S_rho, S_TP)) &&
         all(isfinite, lnphi)

    return (rho_mol_m3=rho,
            rho_kg_m3=rho * sum(composition .* masses) / 1000,
            Z=q.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S_rho, Sres_TP_J_mol_K=S_TP,
            Ures_J_mol=U, Gres_J_mol=G,
            lnphi=lnphi, mu_res_over_RT=mu,
            converged=ok, T_K=T, P_Pa=calculated_P,
            pressure_residual_Pa=calculated_P - P,
            eta=eta, phase=selection,
            density_roots_mol_m3=roots ./ iso.eta_per_rho,
            message=ok ? "Density and thermodynamic properties converged." :
                         "Final pressure or finiteness check failed.")
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

end