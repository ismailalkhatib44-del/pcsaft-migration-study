"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous PC-SAFT isotherm at a specified positive molar
density. Mechanical instability and negative calculated pressures are
permitted on this fixed-density isotherm.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, z, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _positive(rho_mol_m3, "molar density")
    c = _prepare(T, z, p)
    e = rho * c.volume
    0.0 < e <= MAX_ETA ||
        throw(DomainError(e, "packing fraction outside the physical range"))
    me = _mechanical(c, e)
    rt = R * T
    pressure = rho * rt * me.Z
    ares = rt * me.a
    all(isfinite, (pressure, me.Z, ares, me.D)) ||
        error("nonfinite fixed-density result")
    return (
        P_Pa=pressure,
        Z=me.Z,
        Ares_J_mol=ares,
        eta=e,
        dP_drho=rt * me.D,
        converged=true
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Solve the homogeneous state for `"vapor"`, `"liquid"` or `"stable"`.
The requested entropy field uses the fixed-volume ideal-gas reference
of the supplied public results. The fixed-pressure entropy is also returned.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, z, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    mass = _positive_vector(molar_mass_g_mol, length(z), "molar_mass_g_mol")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _prepare(T, z, p)
    e = _select_density(c, T, P, phase)
    rho = e / c.volume
    me = _mechanical(c, e)
    rt = R * T
    Z = P / (rho * rt)
    Z > 0.0 && isfinite(Z) || error("invalid compressibility factor")

    # Temperature derivative at constant molar density. The effective
    # segment diameters and packing fraction both vary with temperature.
    ct = _prepare(_seed(T), z, p)
    at = _energy(ct, rho * ct.volume)
    ares = rt * me.a
    hres = rt * (Z - 1.0 - T * at.first)
    sres = -R * (me.a + T * at.first)
    sres_tp = sres + R * log(Z)
    g = me.a + (Z - 1.0) - log(Z)

    if length(z) == 1
        lnphi = [g]
    else
        cx = _composition_model(T, z, p)
        ax = _composition_energy(cx, rho).first
        lnphi = [g + z[2] * ax, g - z[1] * ax]
    end

    molar_mass = sum(z[i] * mass[i] for i in eachindex(z))
    rho_mass = rho * molar_mass * 1.0e-3
    all(isfinite, (rho, rho_mass, Z, ares, hres, sres, sres_tp, g)) &&
        all(isfinite, lnphi) || error("nonfinite state result")

    return (
        rho_mol_m3=rho,
        rho_kg_m3=rho_mass,
        Z=Z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        Sres_TP_J_mol_K=sres_tp,
        Gres_J_mol=rt * g,
        lnphi=lnphi,
        eta=e,
        dP_drho=rt * me.D,
        converged=true
    )
end