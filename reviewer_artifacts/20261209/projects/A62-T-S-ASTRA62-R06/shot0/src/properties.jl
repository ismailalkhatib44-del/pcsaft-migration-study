"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous density directly. Pressure is in Pa and residual
Helmholtz energy is in J/mol. The input density is molar density.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    composition, params = _inputs(x, m, sigma_A, epsilon_K, kij)
    q = _isotherm(T, composition, params)
    t = q.pack * rho
    0.0 < t <= ETA_MAX ||
        throw(DomainError(t, "Packing fraction exceeds the physical range"))

    z = _compressibility(q, t)
    a = _helmholtz(q, t)
    pressure = rho * R * T * z
    energy = R * T * a
    all(isfinite, (pressure, z, energy)) ||
        error("Nonfinite fixed-density equation of state result")

    return (P_Pa=pressure, Z=z, Ares_J_mol=energy,
            eta=t, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Solve the homogeneous PC-SAFT state. `phase` accepts "stable", "vapor"
and "liquid". Fugacity coefficients are returned as natural logarithms.

`Sres_J_mol_K` uses the ideal-gas reference at equal temperature and
density. `Sres_TP_J_mol_K` uses equal temperature and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))

    composition, params = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _positive_vector(molar_mass_g_mol, length(composition),
                              "molar_mass_g_mol")
    q = _isotherm(T, composition, params)
    target = P / (R * T)
    rho = _select_density(q, target, phase)

    # The specified pressure gives the best conditioned Z for dense roots.
    z = target / rho
    z > 0.0 && isfinite(z) || error("Invalid compressibility factor")
    a, mu = _chemical(T, rho, composition, params, q, z)
    lnphi = mu .- log(z)

    # Tda is T times the derivative of the reduced residual energy at
    # fixed molar density and composition, as required by A.46 and A.48.
    Tda = _temperature_derivative(T, rho, composition, params)
    Ares = R * T * a
    Hres = R * T * (z - 1.0 - Tda)
    Sres = -R * (a + Tda)
    Sres_TP = Sres + R * log(z)
    Gres = R * T * (a + z - 1.0 - log(z))
    mean_mass = sum(composition[i] * masses[i] for i in eachindex(masses))
    mass_density = rho * mean_mass * 1.0e-3

    all(isfinite, (rho, z, Ares, Hres, Sres, Sres_TP, Gres, mass_density)) &&
        all(isfinite, lnphi) ||
        error("Nonfinite thermodynamic result")

    return (rho_mol_m3=rho, rho_kg_m3=mass_density,
            P_Pa=P, T_K=T, Z=z, eta=q.pack * rho,
            Ares_J_mol=Ares, Hres_J_mol=Hres,
            Sres_J_mol_K=Sres, Sres_TP_J_mol_K=Sres_TP,
            Gres_J_mol=Gres, lnphi=lnphi, mu_res_RT=mu,
            converged=true)
end