"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous fluid at specified temperature and molar density.
The pressure is returned in Pa and residual Helmholtz energy in J/mol.
The equation can also be evaluated in a mechanically unstable region.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    fractions, params = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _mix(T, fractions, params)
    eta = rho * c.volume
    0.0 < eta <= ETA_MAX ||
        throw(DomainError(eta, "Packing fraction is outside the physical range"))
    z = 1.0 + _zres(c, eta)
    a = _helmholtz(c, eta)
    pressure = rho * R * T * z
    energy = R * T * a
    all(isfinite, (pressure, z, energy)) ||
        error("Nonfinite fixed-density PC-SAFT result")
    return (P_Pa=pressure, Z=z, Ares_J_mol=energy, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Solve for a pure or binary homogeneous state. Phase can be `"vapor"`,
`"liquid"` or `"stable"`. The reported entropy follows the fixed-volume
residual convention of the supplied public data. The fixed-pressure
residual entropy is also available as `Sres_TP_J_mol_K`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))
    fractions, params = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _positive_vector(molar_mass_g_mol, "molar_mass_g_mol",
                              length(fractions))

    c = _mix(T, fractions, params)
    pr = P / (R * T)
    eta = _select_root(c, pr, phase)
    rho = eta / c.volume

    # Recover Z from the specified pressure after checking the EOS root.
    # This avoids cancellation of large contributions in low-pressure liquids.
    z = pr / rho
    a = _helmholtz(c, eta)
    taT = _temperature_term(T, rho, fractions, params)
    Ares = R * T * a
    Hres = R * T * (z - 1.0 - taT)
    Sres = -R * (a + taT)
    SresTP = Sres + R * log(z)

    # A.32-A.33. For two components the projected composition gradient
    # is (x2 * da/dx1, -x1 * da/dx1) along x2 = 1-x1.
    common = a + z - 1.0
    if length(fractions) == 1
        mu = [common]
    else
        cx = _composition_mix(T, fractions, params)
        ax, _ = _composition_derivatives(cx, rho)
        mu = [common + fractions[2] * ax,
              common - fractions[1] * ax]
    end
    lnphi = mu .- log(z)
    mass = sum(map(*, fractions, masses)) * 1.0e-3
    massdensity = rho * mass
    all(isfinite, (rho, massdensity, z, Ares, Hres, Sres, SresTP)) &&
        all(isfinite, lnphi) ||
        error("Nonfinite homogeneous PC-SAFT result")

    return (rho_mol_m3=rho, rho_kg_m3=massdensity, Z=z,
            Ares_J_mol=Ares, Hres_J_mol=Hres, Sres_J_mol_K=Sres,
            Sres_TP_J_mol_K=SresTP, lnphi=lnphi,
            mu_res_over_RT=mu, eta=eta, P_Pa=P, converged=true)
end