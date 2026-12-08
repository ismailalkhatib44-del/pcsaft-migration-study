module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30

include("eos.jl")
include("roots.jl")
include("bubble.jl")

"""
    evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at specified temperature (K) and molar density
(mol/m³). Return pressure (Pa), compressibility factor, residual molar
Helmholtz energy (J/mol), and convergence status. Zero density returns
the exact ideal-gas limit. Negative pressures on tensile branches are
allowed; convergence does not imply mechanical or phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    c = _context(T, xx, p)
    eta = rho * c.factor
    0 <= eta < 1 ||
        throw(DomainError(eta, "packing fraction must satisfy 0 <= eta < 1"))
    v = _ateta(c, eta)
    P = rho * R * T * v.Z
    A = R * T * v.a
    all(isfinite, (P, v.Z, A)) ||
        throw(ErrorException("nonfinite PC-SAFT result"))
    return (P_Pa=P, Z=v.Z, Ares_J_mol=A, converged=true,
            rho_mol_m3=rho, packing_fraction=eta)
end

"""
    evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Homogeneous state at T (K), P (Pa), and normalized mole fractions.
`phase` is "vapor", "liquid", or "stable". Vapor/liquid select the
lowest/highest mechanically stable density root. Stable selects the
minimum Gibbs energy among homogeneous roots at the supplied composition.

Ares and Sres reference the ideal gas at the same T, molar density, and
composition. Hres references ideal-gas enthalpy at the same T and
composition. Sres_TP_J_mol_K additionally provides the entropy departure
from the ideal gas at the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    xx = _composition(x, n)
    masses = _positive_vector(molar_mass_g_mol, "molar masses")
    length(masses) == n ||
        throw(ArgumentError("molar mass vector has the wrong length"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _context(T, xx, p)
    roots = _density_roots(c, P * c.factor / (R * T))
    isempty(roots) &&
        throw(ErrorException("no mechanically stable density root found"))
    index = if ph == "vapor"
        1
    elseif ph == "liquid"
        length(roots)
    else
        argmin([_gibbs(r) for r in roots])
    end
    root = roots[index]
    props = _state_properties(c, root.rho, p)
    abs(props.P_Pa - P) <= max(1.0e-4, 2.0e-8 * P) ||
        throw(ErrorException("density root failed the pressure residual check"))
    return merge(props,
        (rho_mass_kg_m3=root.rho * dot(xx, masses) * 1.0e-3,
         phase=ph, roots_found=length(roots), converged=true))
end

function _state_properties(c, rho, p)
    v = _chemical(c, rho, p)
    v.Z > 0 || throw(DomainError(v.Z, "fugacity requires positive Z"))
    h = 1.0e-20 * c.T
    ct = _context(complex(c.T, h), c.x, p)
    at = imag(_ateta(ct, rho * ct.factor).a) / h
    A = R * c.T * v.a
    H = R * c.T * (-c.T * at + v.Z - 1)
    S = -R * (v.a + c.T * at)
    lnphi = v.mu .- log(v.Z)
    all(isfinite, (A, H, S, v.Z)) && all(isfinite, lnphi) ||
        throw(ErrorException("nonfinite state properties"))
    return (rho_mol_m3=rho, P_Pa=rho * R * c.T * v.Z,
            Z=v.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=S + R * log(v.Z),
            lnphi=lnphi, mu_res_RT=v.mu, packing_fraction=rho * c.factor)
end

end