"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous PC-SAFT pressure and residual molar Helmholtz
energy at a specified positive molar density. A negative calculated
pressure is retained when evaluating a tensile or unstable state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _positive(rho_mol_m3, "molar density")
    f, fractions = _inputs(x, m, sigma_A, epsilon_K, kij)
    s = _isotherm(f, T, fractions)
    eta = rho * s.volume
    0.0 < eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the physical range"))
    a, zr = _eos(s, eta)
    z = 1.0 + zr
    pressure = rho * R * T * z
    ares = R * T * a
    all(isfinite, (pressure, z, ares)) ||
        error("Nonfinite fixed-density PC-SAFT result")
    return (P_Pa=pressure, Z=z, Ares_J_mol=ares, converged=true)
end

# A.33, with a single independent mole fraction for a binary mixture.
function _chemical_potentials(f, T, x, rho, a, zr)
    common = a + zr
    if length(x) == 1
        return [common]
    end
    ax, _ = _composition_derivatives(f, T, x, rho)
    return [common + x[2] * ax, common - x[1] * ax]
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is `"vapor"`, `"liquid"` or `"stable"`.
The first two choose the lowest and highest mechanically stable density
roots. The last selects the root of minimum molar Gibbs energy.

`Sres_J_mol_K` uses the same-temperature, same-density ideal reference
of the public data. `Sres_P_J_mol_K` gives the same-pressure convention.
Fugacity coefficients are returned as natural logarithms.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    f, fractions = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _positive_vector(molar_mass_g_mol, length(fractions),
                              "molar_mass_g_mol")
    s = _isotherm(f, T, fractions)
    target = P * s.volume / (R * T)
    isfinite(target) && target > 0.0 ||
        error("Invalid scaled pressure")
    eta = _select_density(s, target, phase)
    rho = eta / s.volume

    a, _ = _eos(s, eta)
    # Enforce the specified pressure after the safeguarded density solve.
    # This improves the logarithm of Z in low-pressure liquid states.
    z = target / eta
    zr = z - 1.0
    at = _temperature_derivative(f, T, fractions, rho)
    ares = R * T * a
    hres = R * T * (zr - T * at)
    sres = -R * (a + T * at)
    sres_p = sres + R * log(z)
    mu = _chemical_potentials(f, T, fractions, rho, a, zr)
    lnphi = mu .- log(z)
    mass_density = rho * sum(fractions .* masses) * 1.0e-3

    if !all(isfinite, (rho, z, ares, hres, sres, sres_p, mass_density)) ||
       !all(isfinite, lnphi) || rho <= 0.0 || z <= 0.0
        error("Invalid homogeneous PC-SAFT result")
    end

    return (rho_mol_m3=rho, rho_kg_m3=mass_density,
            mass_density_kg_m3=mass_density, Z=z,
            Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=sres, Sres_P_J_mol_K=sres_p,
            lnphi=lnphi, mu_res_over_RT=mu, converged=true)
end