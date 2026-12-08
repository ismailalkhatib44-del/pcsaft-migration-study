"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous equation of state directly at prescribed molar
density, including the mathematical continuation through a two-phase loop.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    f = _fluid(m,sigma_A,epsilon_K,kij)
    xx = _composition(x,f.n)
    c = _ordinary(f,T,xx)
    e = rho*c.vol
    (0.0 < e <= ETA_MAX) ||
        throw(DomainError(e, "density exceeds the physical packing range"))

    a = _mechanical(c,e)
    P = rho*R*T*a.Z
    A = R*T*a.a
    ok = all(isfinite,(P,a.Z,A,a.B))
    return (P_Pa=P, Z=a.Z, Ares_J_mol=A, converged=ok,
            eta=e, dP_drho=R*T*a.B,
            mechanically_stable=a.B > 0.0)
end

function _state_failure(n)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN,n), phi=fill(NaN,n),
            eta=NaN, dP_drho=NaN, converged=false)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state using the lowest-density, highest-density or
minimum-Gibbs-energy mechanically stable root. The phase selector is
"vapor", "liquid" or "stable".

The public entropy field uses the equal-temperature, equal-density
ideal-gas reference. Sres_TP_J_mol_K provides the equal-pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase in ("stable","vapor","liquid") ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))

    f = _fluid(m,sigma_A,epsilon_K,kij)
    xx = _composition(x,f.n)
    masses = _positive_pair(molar_mass_g_mol,f.n,"molar_mass_g_mol")
    c = _ordinary(f,T,xx)
    RT = R*T
    target = P/RT
    e = _select_root(c,target,phase)
    e === nothing && return _state_failure(f.n)

    rho = e/c.vol
    cx = _composition_model(f,T,xx)
    a = _derivatives(cx,rho)
    theta = _temperature_derivative(f,T,xx,rho)
    z = target/rho
    (isfinite(z) && z > 0.0) || return _state_failure(f.n)

    # theta = T (partial ares/partial T) at fixed density and composition.
    # The public reference entropy uses the same-volume ideal state.
    A = RT*a.v
    H = RT*(-theta + (z-1.0))
    S = R*(-a.v-theta)
    logz = log(z)
    STP = S + R*logz
    g = a.v + (z-1.0) - logz
    G = RT*g

    # a.s is the constrained derivative along (dx1, dx2) = (1,-1).
    # This is equivalent to projecting the unconstrained derivatives in A.33.
    if f.n == 1
        lnphi = [g]
    else
        lnphi = [g + xx[2]*a.s, g - xx[1]*a.s]
    end
    phi = exp.(lnphi)
    massrho = rho*(xx[1]*masses[1]+xx[2]*masses[2])*1.0e-3

    B = _slope(a)
    ok = all(isfinite,(rho,massrho,z,A,H,S,STP,G,B)) &&
         all(isfinite,lnphi) && B >= -1.0e-9
    ok || return _state_failure(f.n)

    return (rho_mol_m3=rho, rho_kg_m3=massrho, Z=z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=STP, Gres_J_mol=G,
            lnphi=lnphi, phi=phi, eta=e, dP_drho=RT*B,
            converged=true)
end