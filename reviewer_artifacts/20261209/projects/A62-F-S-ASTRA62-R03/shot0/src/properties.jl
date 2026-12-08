"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous PC-SAFT isotherm at a specified molar density.
Pressure is in Pa and residual Helmholtz energy is in J/mol.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, f = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _realnumber(rho_mol_m3, "rho_mol_m3")
    rho >= 0.0 || throw(ArgumentError("rho_mol_m3 cannot be negative"))
    c = _coefficients(f, T, xx)
    eta = rho * c.v
    0.0 <= eta <= MAX_ETA ||
        throw(DomainError(eta, "packing fraction exceeds the physical range"))

    z = 1 + _zres(c, eta)
    a = _ares(c, eta)
    pressure = rho * R * T * z
    energy = R * T * a
    all(isfinite, (z, pressure, energy)) ||
        error("Nonfinite fixed-density PC-SAFT result")

    return (P_Pa=pressure, Z=z, Ares_J_mol=energy,
            packing_fraction=eta, converged=true)
end

function _lnphi(f::Fluid{1}, T, x, rho, a, z)
    return [a + (z - 1) - log(z)]
end

function _lnphi(f::Fluid{2}, T, x, rho, a, z)
    delta = _composition_derivative(f, T, x, rho)
    g = a + (z - 1) - log(z)
    return [g + x[2] * delta, g - x[1] * delta]
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous density and return residual molar properties.
`phase` accepts "stable", "vapor", or "liquid". The primary entropy
field uses the equal-temperature, equal-volume ideal reference of
the supplied public states. The equal-pressure entropy is also returned.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, f = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "P_Pa")
    mw = _positive_vector(molar_mass_g_mol, length(xx), "molar_mass_g_mol")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _coefficients(f, T, xx)
    b = P / (R * T)
    eta = _density_root(c, b, phase)
    rho = eta / c.v
    z = b / rho
    isfinite(z) && z > 0.0 ||
        error("Invalid compressibility factor at the density root")

    a = _ares(c, eta)
    td = _temperature_derivative(f, T, xx, rho)
    lnphi = _lnphi(f, T, xx, rho, a, z)

    A = R * T * a
    H = R * T * (-td + (z - 1))
    Sv = -R * (a + td)
    Sp = Sv + R * log(z)
    G = R * T * (a + (z - 1) - log(z))
    mwmix = sum(xx[i] * mw[i] for i in 1:length(xx))
    massrho = rho * mwmix * 1.0e-3

    all(isfinite, (rho, massrho, A, H, Sv, Sp, G)) &&
        all(isfinite, lnphi) ||
        error("Nonfinite homogeneous-state PC-SAFT result")

    return (rho_mol_m3=rho, rho_kg_m3=massrho, Z=z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Sv,
            Sres_TP_J_mol_K=Sp, Gres_J_mol=G, lnphi=lnphi,
            packing_fraction=eta, converged=true)
end