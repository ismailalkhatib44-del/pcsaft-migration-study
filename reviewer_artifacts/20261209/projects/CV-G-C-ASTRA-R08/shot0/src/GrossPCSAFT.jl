module GrossPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1e-30
const ETA_MAX = pi / (3 * sqrt(2.0)) - 1e-10

include("core.jl")
include("density.jl")
include("equilibrium.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at specified molar density. Density may be zero.
All external quantities are SI except sigma_A. Negative calculated pressures
and mechanically unstable states are permitted for this fixed-density operation.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    model, X = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _prepare(T, X, model)
    eta = rho * c.k3
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must lie in [0, $(ETA_MAX))"))
    q = _point(c, eta)
    ok = all(isfinite, (q.P, q.Z, q.a, q.dpdeta))
    return (
        P_Pa = q.P,
        Z = q.Z,
        Ares_J_mol = R * T * q.a,
        dP_drho = q.dpdeta * c.k3,
        packing_fraction = eta,
        mechanically_stable = q.dpdeta > 0,
        converged = ok,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous density root. "vapor" selects the
lowest density, "liquid" the highest, and "stable" the least molar Gibbs energy
among roots at the supplied composition.

Sres_J_mol_K uses the same-temperature, same-density ideal-gas reference,
matching the supplied public table. Sres_TP_J_mol_K provides the pressure
reference of Gross and Sadowski Appendix A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    model, X = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(X))
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _prepare(T, X, model)
    branches = _branches(c)
    roots = _pressure_roots(c, branches, P)
    isempty(roots) && return _state_failure(length(X), "No converged stable density root")

    eta = if phase_name == "vapor"
        first(roots)
    elseif phase_name == "liquid"
        last(roots)
    else
        scores = [_g_pressure(c, e, P) for e in roots]
        roots[argmin(scores)]
    end

    q = _chemical(c, eta, model)
    q.Z > 0 || return _state_failure(length(X), "Nonpositive compressibility factor")
    aT = _alpha(Jet(T, 1.0, 0.0), q.rho, X, model).d
    lnZ = log(q.Z)
    lnphi = q.mu .- lnZ
    A = R * T * q.a
    H = R * T * (-T * aT + q.Z - 1)
    S_tv = R * (-T * aT - q.a)
    S_tp = S_tv + R * lnZ
    G = R * T * (q.a + q.Z - 1 - lnZ)

    if !all(isfinite, (q.rho, q.Z, A, H, S_tv, S_tp, G)) ||
       !all(isfinite, lnphi)
        return _state_failure(length(X), "Nonfinite thermodynamic result")
    end

    return (
        rho_mol_m3 = q.rho,
        rho_mass_kg_m3 = q.rho * sum(X .* masses) / 1000,
        Z = q.Z,
        Ares_J_mol = A,
        Hres_J_mol = H,
        Sres_J_mol_K = S_tv,
        Sres_TV_J_mol_K = S_tv,
        Sres_TP_J_mol_K = S_tp,
        Gres_J_mol = G,
        lnphi = lnphi,
        P_calculated_Pa = q.P,
        pressure_residual_Pa = q.P - P,
        packing_fraction = eta,
        dP_drho = q.dpdeta * c.k3,
        density_root_count = length(roots),
        phase = phase_name,
        converged = true,
    )
end

function _state_failure(n, message)
    return (
        rho_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        Sres_TV_J_mol_K = NaN,
        Sres_TP_J_mol_K = NaN,
        Gres_J_mol = NaN,
        lnphi = fill(NaN, n),
        converged = false,
        message = message,
    )
end

end