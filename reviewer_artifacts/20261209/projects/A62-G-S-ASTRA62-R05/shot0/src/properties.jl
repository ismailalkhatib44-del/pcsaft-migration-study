# For a normalized binary mixture, differentiation in the direction
# (1,-1) gives the chemical potential difference directly. The weighted
# mean of ln(phi) is the reduced residual Gibbs energy.
function _point(f, T, x, c, eta, target)
    rho = eta/c.b
    z = target/eta
    if f.n == 1
        a = _energy(c,_rvar(eta))
    else
        xd = (_cvar(x[1]),_cvar(x[2],-1.0))
        cd = _mix(f,T,xd)
        a = _energy(cd,cd.b*_rvar(rho))
    end

    g = a.v+(z-1.0)-log(z)
    ln1 = g+x[2]*a.c
    ln2 = g-x[1]*a.c
    D = 1.0+2.0*a.r+a.rr

    # At fixed pressure, the composition curvature includes the density
    # response. vol is d(ln phi_1 - ln phi_2)/d(ln P) at fixed x.
    if D > 0.0
        vol = z*a.rc/D
        stiff = 1.0+x[1]*x[2]*(a.cc-a.rc*a.rc/D)
    else
        vol = NaN
        stiff = NaN
    end
    return (rho=rho, eta=eta, Z=z, a=a.v, g=g,
            ln1=ln1, ln2=ln2, ax=a.c, D=D, vol=vol, stiff=stiff)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous PC-SAFT state at an imposed molar density.
The pressure may be negative on a tensile portion of an isotherm.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, f = _inputs(T_K,x,m,sigma_A,epsilon_K,kij)
    rho = _positive(rho_mol_m3,"molar density")
    c = _checked_mix(f,T,xx)
    eta = rho*c.b
    0.0 < eta <= ETA_MAX ||
        throw(DomainError(eta,"packing fraction outside the physical range"))
    q = _mechanics(c,eta)
    P = rho*R*T*q.Z
    A = R*T*q.a
    all(isfinite,(P,q.Z,A,q.slope)) ||
        throw(ErrorException("nonfinite fixed-density EOS evaluation"))
    return (P_Pa=P, Z=q.Z, Ares_J_mol=A, converged=true,
            eta=eta, dP_drho_J_mol=R*T*q.slope)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous EOS for a vapor, liquid or stable density root.
Sres_J_mol_K uses the fixed-temperature, fixed-density ideal reference
of the supplied public results. Sres_PT_J_mol_K uses the ideal gas at
the same temperature and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, f = _inputs(T_K,x,m,sigma_A,epsilon_K,kij)
    P = _positive(P_Pa,"pressure")
    mass = _vector(molar_mass_g_mol,f.n,"molar_mass_g_mol")
    phase isa AbstractString && phase in ("stable","vapor","liquid") ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))

    c = _checked_mix(f,T,xx)
    target = P*c.b/(R*T)
    eta = _select_root(c,target,phase)
    s = _point(f,T,xx,c,eta,target)

    # Differentiate at constant physical density, allowing the effective
    # diameters, packing fraction and dispersion integrals to change.
    ct = _mix(f,_cvar(T),xx)
    at = _energy(ct,ct.b*s.rho).c
    RT = R*T
    A = RT*s.a
    H = RT*((s.Z-1.0)-T*at)
    S = R*(-s.a-T*at)
    SPT = S+R*log(s.Z)
    G = RT*s.g
    M = xx[1]*mass[1]+xx[2]*mass[end]
    lnphi = f.n == 1 ? [s.ln1] : [s.ln1,s.ln2]

    all(isfinite,(s.rho,s.Z,A,H,S,SPT,G,M)) && all(isfinite,lnphi) ||
        throw(ErrorException("nonfinite homogeneous-state properties"))
    return (rho_mol_m3=s.rho, rho_kg_m3=s.rho*M*1.0e-3,
            Z=s.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_PT_J_mol_K=SPT, Gres_J_mol=G, lnphi=lnphi,
            P_Pa=P, eta=eta, converged=true)
end