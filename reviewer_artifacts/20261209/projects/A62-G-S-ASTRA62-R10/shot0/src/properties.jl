"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous state at specified positive molar density.
Pressure is in Pa and residual Helmholtz energy is in J/mol.
The EOS can return negative pressure on a nonstable isotherm.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _positive(rho_mol_m3, "molar density")
    f = _fluid(m, sigma_A, epsilon_K, kij)
    fractions = _composition(x, f.n)
    p = _checked_mixture(T, fractions, f)
    eta = rho * p.b
    _check_eta(eta)
    state = _mechanical(p, eta)
    P = rho * R * T * state.Z
    A = R * T * state.a
    all(isfinite, (P, A, state.Z, state.slope)) ||
        error("nonfinite fixed-density EOS result")
    (P_Pa = P,
     Z = state.Z,
     Ares_J_mol = A,
     dP_drho = R * T * state.slope,
     converged = true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve for a homogeneous state at positive temperature and pressure.
The phase selector is "stable", "vapor" or "liquid".
`Sres_J_mol_K` uses the equal-temperature, equal-density ideal reference
of the supplied public results. `Sres_TP_J_mol_K` uses equal T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))
    f = _fluid(m, sigma_A, epsilon_K, kij)
    fractions = _composition(x, f.n)
    masses = _positive_pair(molar_mass_g_mol, f.n, "molar_mass_g_mol")
    p = _checked_mixture(T, fractions, f)

    RT = R * T
    target = P * p.b / RT
    eta = _select_density(p, target, phase)
    rho = eta / p.b
    state = _mechanical(p, eta)

    # Use the specified pressure at a converged root to avoid loss of
    # significant digits in Z for a low-pressure compressed liquid.
    Z = P / (rho * RT)
    Z > 0.0 && isfinite(Z) || error("invalid compressibility factor")
    a = state.a
    dadt = _temperature_derivative(T, fractions, f, rho)
    ax = _composition_derivatives(T, fractions, f, p, eta).ax

    logz = log(Z)
    gres = a + (Z - 1.0) - logz
    lnphi = f.n == 1 ? [gres] :
        [gres + fractions[2] * ax, gres - fractions[1] * ax]

    A = RT * a
    H = RT * (-T * dadt + Z - 1.0)
    Sv = R * (-T * dadt - a)
    Sp = Sv + R * logz
    G = RT * gres
    mass_density = rho * (fractions[1] * masses[1] +
                          fractions[2] * masses[2]) * 1.0e-3

    all(isfinite, (rho, Z, A, H, Sv, Sp, G, mass_density)) &&
        all(isfinite, lnphi) || error("nonfinite homogeneous-state result")

    (rho_mol_m3 = rho,
     rho_kg_m3 = mass_density,
     Z = Z,
     Ares_J_mol = A,
     Hres_J_mol = H,
     Sres_J_mol_K = Sv,
     Sres_TP_J_mol_K = Sp,
     Gres_J_mol = G,
     lnphi = lnphi,
     converged = true)
end