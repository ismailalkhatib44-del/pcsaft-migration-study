"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous PC-SAFT isotherm at specified positive molar density.
The result also reports the isothermal pressure derivative and mechanical
stability. Negative calculated pressures are possible on an isotherm.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    f = _fluid(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, f.n)
    c = _checked_mix(f, T, xx)
    eta = rho*c.b
    (0.0 < eta <= ETA_MAX) ||
        throw(DomainError(eta, "packing fraction is outside the physical range"))
    s = _mechanical(c, eta)
    P = rho*R*T*s.Z
    A = R*T*s.a
    all(isfinite, (P, s.Z, A, s.D)) ||
        throw(ErrorException("nonfinite fixed-density result"))
    (P_Pa=P, Z=s.Z, Ares_J_mol=A,
     dP_drho=R*T*s.D, mechanically_stable=s.D > 0.0,
     eta=eta, converged=true)
end

# For a binary mixture the constrained derivative da/dx1 is the
# difference of the two unconstrained derivatives in A.33.
function _lnphi(f, T, x, rho, g)
    if f.n == 1
        return [g]
    end
    cx = _composition_mix(f, T, x)
    ax = _partials(cx, rho).x
    [g+x[2]*ax, g-x[1]*ax]
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous state at fixed temperature, pressure and composition.
Phase may be `"stable"`, `"vapor"` or `"liquid"`. The main entropy field
uses the fixed-volume residual convention of the supplied public table.
`Sres_TP_J_mol_K` gives the fixed-pressure residual entropy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    (phase isa AbstractString && phase in ("stable", "vapor", "liquid")) ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))
    f = _fluid(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, f.n)
    masses = _pair(molar_mass_g_mol, f.n, "molar_mass_g_mol")
    c = _checked_mix(f, T, xx)
    eta = _density(c, T, P, phase)
    rho = eta/c.b
    s = _mechanical(c, eta)

    RT = R*T
    Z = P/(rho*RT)
    zr = Z-1.0
    logZ = log(Z)

    # tder = T*(partial ares / partial T) at constant molar density.
    tder = _thermal(f, T, xx, rho)
    A = RT*s.a
    U = -RT*tder
    H = RT*(zr-tder)
    Sv = R*(-tder-s.a)
    Sp = Sv + R*logZ
    g = s.a + zr - logZ
    lnphi = _lnphi(f, T, xx, rho, g)
    mass_density = rho*(xx[1]*masses[1]+xx[2]*masses[2])*1.0e-3

    (all(isfinite, (rho, Z, A, H, Sv, Sp, g, mass_density)) &&
     all(isfinite, lnphi) && Z > 0.0 && s.D > 0.0) ||
        throw(ErrorException("nonfinite or mechanically unstable state"))

    (rho_mol_m3=rho, rho_kg_m3=mass_density,
     Z=Z, Ares_J_mol=A, Hres_J_mol=H,
     Sres_J_mol_K=Sv, Sres_TP_J_mol_K=Sp,
     Ures_J_mol=U, Gres_J_mol=RT*g,
     lnphi=lnphi, P_Pa=P, eta=eta,
     dP_drho=RT*s.D, converged=true)
end