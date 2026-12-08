"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT pressure at fixed molar density.
External units are K, mol/m³, Pa, and J/mol; sigma_A is in angstrom.
Zero density returns the analytic ideal-gas limit. Negative calculated
pressures are permitted for homogeneous EOS evaluations.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xv, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    c = _context(T, xv, p)
    eta = rho * c.factor
    isfinite(eta) && 0.0 <= eta < ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction must be below pi/(3*sqrt(2))"))
    Z = _z(c, eta)
    A = R * T * _a(c, eta)
    P = rho * R * T * Z
    ok = isfinite(P) && isfinite(Z) && isfinite(A)
    return (
        P_Pa=P, Z=Z, Ares_J_mol=A, converged=ok,
        rho_mol_m3=rho, eta=eta,
    )
end

function _state_failure(n, reason)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN, Ures_J_mol=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), mu_res_RT=fill(NaN, n),
        converged=false, reason=reason, eta=NaN,
        pressure_residual_Pa=NaN, density_roots_mol_m3=Float64[],
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Return a homogeneous PC-SAFT state. `phase` is "vapor", "liquid", or
"stable". Vapor/liquid select the lowest/highest mechanically stable
density root. Stable minimizes Gibbs energy among those roots at the
specified composition; it does not perform a mixture flash.

`Sres_J_mol_K` is residual entropy relative to the ideal gas at the same
T and molar density, matching the supplied public table.
`Sres_PT_J_mol_K` additionally provides the same-T,P entropy departure.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase,
)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    xv, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xv))
    selected_phase = _phase(phase)
    c = _context(T, xv, p)
    roots = _density_roots(c, P)
    isempty(roots) &&
        return _state_failure(length(xv), "no converged mechanically stable density root")
    eta = _select_eta(c, roots, selected_phase)
    rho = eta / c.factor
    chem = _chemical(c, eta)

    # Temperature differentiation is at fixed molar density and composition.
    # The supplied kij is held fixed, including in all caloric derivatives.
    h = 1.0e-20 * T
    aT = imag(_a_at(complex(T, h), rho, xv, p)) / h
    A = R * T * chem.a
    U = -R * T^2 * aT
    H = U + R * T * (chem.Z - 1.0)
    S_rho = -R * (chem.a + T * aT)
    S_PT = S_rho + R * log(chem.Z)
    G = R * T * (chem.a + chem.Z - 1.0 - log(chem.Z))

    if !(all(isfinite, (rho, A, U, H, S_rho, S_PT, G, chem.Z)) &&
         all(isfinite, chem.lnphi))
        return _state_failure(length(xv), "nonfinite thermodynamic property")
    end

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(xv .* masses) / 1000.0,
        Z=chem.Z,
        Ares_J_mol=A,
        Hres_J_mol=H,
        Sres_J_mol_K=S_rho,
        Sres_PT_J_mol_K=S_PT,
        Ures_J_mol=U,
        Gres_J_mol=G,
        lnphi=chem.lnphi,
        mu_res_RT=chem.mu,
        converged=true,
        reason="",
        eta=eta,
        pressure_residual_Pa=rho * R * T * chem.Z - P,
        density_roots_mol_m3=roots ./ c.factor,
    )
end