"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT at prescribed temperature and molar
density. Zero density gives the ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _finite_number(rho_mol_m3, "molar density")
    rho >= 0.0 || throw(ArgumentError("molar density must be nonnegative"))
    fl, xx = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _mix(fl, T, xx)
    eta = rho * c.b
    0.0 <= eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the physical range"))
    z = _z(c, eta)
    A = R * T * _alpha(c, eta)
    P = rho * R * T * z
    all(isfinite, (P, z, A)) ||
        throw(ErrorException("nonfinite fixed-density result"))
    return (P_Pa=P, Z=z, Ares_J_mol=A, converged=true)
end

# Chemical potentials obtained from the derivative of the complete
# residual Helmholtz energy, including the explicit chain weights.
function _lnphi(fl, T, x, rho, alpha, z)
    g = alpha + (z - 1.0) - log(z)
    fl.n == 1 && return [g]
    ax, _ = _composition_derivatives(fl, T, x, rho)
    return [g + x[2] * ax, g - x[1] * ax]
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous equation of state. The phase selector is
"stable", "vapor", or "liquid". Sres_J_mol_K uses the equal-density
ideal-gas reference of the supplied public results. The equal-pressure
reference is returned separately as Sres_TP_J_mol_K.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    fl, xx = _inputs(x, m, sigma_A, epsilon_K, kij)
    mass = _positive_pair(molar_mass_g_mol, fl.n, "molar mass")
    c = _mix(fl, T, xx)
    eta = _select_density(c, T, P, phase)
    rho = eta / c.b
    z = P / (rho * R * T)
    alpha = _alpha(c, eta)
    # tau is T times the fixed-density temperature derivative of alpha.
    tau = _temperature_derivative(fl, T, xx, rho)
    A = R * T * alpha
    U = -R * T * tau
    H = R * T * ((z - 1.0) - tau)
    S = -R * (alpha + tau)
    Stp = S + R * log(z)
    lnphi = _lnphi(fl, T, xx, rho, alpha, z)
    rho_mass = rho * (xx[1] * mass[1] + xx[2] * mass[2]) * 1.0e-3
    (all(isfinite, (rho, z, A, U, H, S, Stp, rho_mass)) &&
     all(isfinite, lnphi) && z > 0.0) ||
        throw(ErrorException("nonfinite homogeneous state"))
    return (rho_mol_m3=rho, rho_kg_m3=rho_mass, Z=z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Ures_J_mol=U, Sres_TP_J_mol_K=Stp,
            lnphi=lnphi, converged=true)
end