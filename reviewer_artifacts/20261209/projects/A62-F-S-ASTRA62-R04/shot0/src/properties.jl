"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous PC-SAFT state at fixed molar density. The
zero-density limit is supported. Finite negative pressures on the
homogeneous isotherm are returned without performing a phase split.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, c = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _number(rho_mol_m3, "molar density")
    rho >= 0 || throw(ArgumentError("molar density cannot be negative"))
    p = _mix(T, xx, c)
    e = rho * p.b
    0 <= e <= MAXETA ||
        throw(DomainError(e, "packing fraction exceeds the physical range"))
    z = 1 + _zres(p, e)
    a = R * T * _helm(p, e)
    pressure = rho * R * T * z
    all(isfinite, (z, a, pressure)) ||
        error("Nonfinite fixed-density result")
    return (P_Pa=pressure, Z=z, Ares_J_mol=a, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Invert the homogeneous equation of state. Phase may be "vapor",
"liquid" or "stable". The returned Sres_J_mol_K uses the reference
at equal T and density, as in the supplied public reference values.
Sres_TP_J_mol_K additionally gives the equal-T,P departure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, c = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive(P_Pa, "pressure")
    mass = _vector(molar_mass_g_mol, length(xx), "molar mass")
    (phase isa AbstractString && phase in ("stable", "vapor", "liquid")) ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))
    p = _mix(T, xx, c)
    e = _density(p, T, pressure, phase)
    rho = e / p.b
    z = pressure / (rho * R * T)
    z > 0 || error("Nonpositive compressibility at the selected root")
    a = _helm(p, e)
    tda = _temperature_derivative(T, rho, xx, c)
    hres = R * T * (z - 1 - tda)
    sres = -R * (a + tda)
    sres_tp = sres + R * log(z)
    gres = a + (z - 1) - log(z)
    if length(xx) == 1
        lnphi = [gres]
    else
        dx, _ = _composition_derivatives(T, rho, xx, c)
        lnphi = [gres + xx[2] * dx, gres - xx[1] * dx]
    end
    mw = sum(xx[i] * mass[i] for i in eachindex(xx))
    rhomass = rho * mw * 1.0e-3
    all(isfinite, (rho, z, a, hres, sres, sres_tp, rhomass)) &&
        all(isfinite, lnphi) || error("Nonfinite homogeneous state")
    return (rho_mol_m3=rho, rho_kg_m3=rhomass, Z=z,
            Ares_J_mol=R*T*a, Hres_J_mol=hres,
            Sres_J_mol_K=sres, Sres_TP_J_mol_K=sres_tp,
            Gres_J_mol=R*T*gres, lnphi=lnphi, converged=true)
end