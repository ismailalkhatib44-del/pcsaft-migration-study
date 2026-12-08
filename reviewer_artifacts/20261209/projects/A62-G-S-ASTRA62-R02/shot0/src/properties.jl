"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous PC-SAFT isotherm at fixed molar density.
The result includes pressure, total compressibility and residual Helmholtz
energy. Mechanically unstable states can be inspected with this interface.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, composition, f = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _positive(rho_mol_m3, "molar density")
    mix = _mixture(f, T, composition)
    eta = _check_eta(PACK*rho*mix.M3)
    p = _mechanics(mix, eta)
    P = rho*R*T*p.Z
    A = R*T*p.a
    all(isfinite, (P, p.Z, A, p.D)) ||
        error("nonfinite fixed-density property")
    return (
        P_Pa=P,
        Z=p.Z,
        Ares_J_mol=A,
        dP_drho_J_mol=R*T*p.D,
        packing_fraction=eta,
        converged=true
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Calculate a homogeneous state. The phase selector is `"stable"`, `"vapor"`
or `"liquid"`. Sres_J_mol_K uses the equal-temperature, equal-density
ideal reference of the supplied public results. Sres_TP_J_mol_K reports
the corresponding equal-temperature, equal-pressure departure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, composition, f = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    masses = _pair(molar_mass_g_mol, f.n, "molar_mass_g_mol")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))

    mix = _mixture(f, T, composition)
    rho, Z = _density(mix, T, P, phase)
    p = _point(f, T, composition, rho)
    at = _temperature_derivative(f, T, composition, rho)
    x1, x2 = composition

    # The chemical potential in A.33 simplifies in binary coordinates.
    # For a pure fluid the composition correction vanishes identically.
    lnZ = log(Z)
    gres = p.a + (Z-1.0) - lnZ
    lnphi = f.n == 1 ? [gres] :
        [gres+x2*p.ax, gres-x1*p.ax]

    A = R*T*p.a
    H = R*T*((Z-1.0)-at)
    S = R*(-at-p.a)
    S_tp = S+R*lnZ
    G = R*T*gres
    mass_density = 0.001*rho*(x1*masses[1]+x2*masses[2])

    all(isfinite, (rho, Z, A, H, S, S_tp, G, mass_density)) &&
        all(isfinite, lnphi) || error("nonfinite state property")
    p.D > 0.0 || error("density iteration reached an unstable root")

    return (
        rho_mol_m3=rho,
        rho_kg_m3=mass_density,
        P_Pa=P,
        Z=Z,
        Ares_J_mol=A,
        Hres_J_mol=H,
        Sres_J_mol_K=S,
        Sres_TP_J_mol_K=S_tp,
        Gres_J_mol=G,
        lnphi=lnphi,
        packing_fraction=p.eta,
        dP_drho_J_mol=R*T*p.D,
        converged=true
    )
end