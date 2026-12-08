"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous PC-SAFT pressure at specified molar density.
The returned Helmholtz energy is residual and molar. The derivative
`dP_drho` is evaluated at constant temperature and composition.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    f, fractions = _inputs(x, m, sigma_A, epsilon_K, kij)
    k = _kernel(f, T, fractions)
    eta = rho * k.b
    (isfinite(eta) && 0.0 < eta <= ETA_MAX) ||
        throw(DomainError(eta, "Density exceeds the physical packing range"))

    Z, slope = _curve(k, eta)
    P = rho * R * T * Z
    A = R * T * _helm(k, eta)
    all(isfinite, (P, Z, A, slope)) ||
        error("Nonfinite fixed-density PC-SAFT result")

    return (P_Pa=P, Z=Z, Ares_J_mol=A, dP_drho=R * T * slope,
            packing_fraction=eta, mechanically_stable=slope > 0.0,
            converged=true)
end

# A pressure-root evaluation shared by the state and equilibrium solvers.
function _point(f, T, x, k, eta, P)
    rho = eta / k.b
    # Use the imposed pressure after convergence to preserve precision
    # when the liquid Z results from cancellation of large terms.
    Z = P / (rho * R * T)
    a = _helm(k, eta)
    g = a + Z - 1.0 - log(Z)
    ax, zx = _composition_derivatives(f, T, x, rho)
    slope = _slope(k, eta)
    return (rho=rho, Z=Z, a=a, g=g, ax=ax, zx=zx, slope=slope,
            ln1=g + x[2] * ax, ln2=g - x[1] * ax)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve for a homogeneous state on the `"stable"`, `"vapor"` or `"liquid"`
density branch. `Sres_J_mol_K` uses the equal-temperature, equal-density
ideal-gas reference of the supplied public data. `Sres_TP_J_mol_K` also
provides the equal-temperature, equal-pressure convention.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    f, fractions = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _positive_pair(molar_mass_g_mol, f.n, "molar_mass_g_mol")

    (phase isa AbstractString && phase in ("stable", "vapor", "liquid")) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    k = _kernel(f, T, fractions)
    eta = _select_density(k, T, P, phase)
    point = _point(f, T, fractions, k, eta, P)
    aT = _temperature_derivative(f, T, fractions, point.rho)

    A = R * T * point.a
    H = R * T * (point.Z - 1.0 - T * aT)
    S = -R * (point.a + T * aT)
    STP = S + R * log(point.Z)
    G = R * T * point.g

    mean_mass = fractions[1] * masses[1] + fractions[2] * masses[2]
    mass_density = point.rho * mean_mass * 1.0e-3
    lnphi = f.n == 1 ? [point.g] : [point.ln1, point.ln2]

    all(isfinite, (point.rho, point.Z, point.slope, A, H, S, STP,
                   G, mass_density)) && all(isfinite, lnphi) ||
        error("Nonfinite homogeneous PC-SAFT result")

    return (rho_mol_m3=point.rho, rho_kg_m3=mass_density,
            Z=point.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=STP, Gres_J_mol=G, lnphi=lnphi,
            P_Pa=P, packing_fraction=eta, dP_drho=R * T * point.slope,
            converged=true)
end