"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at specified molar density.
The zero-density limit is supported. States on a mechanically unstable
part of an isotherm are evaluated directly without a phase selection.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, fractions, mix = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _finite_real(rho_mol_m3, "Molar density")
    rho >= 0.0 || throw(ArgumentError("Molar density must be nonnegative"))

    curve = _isotherm(T, fractions, mix)
    eta = rho * curve.pack
    eta <= MAX_PACKING ||
        throw(DomainError(eta, "Density exceeds the closest-packing limit"))

    a = _at_packing(curve, eta)
    Z = 1.0 + a.r
    P = rho * R * T * Z
    A = R * T * a.v
    slope = R * T * _slope(a)

    ok = isfinite(P) && isfinite(Z) && isfinite(A) && isfinite(slope)
    return (P_Pa=P, Z=Z, Ares_J_mol=A, converged=ok,
            dP_drho_J_mol=slope, packing_fraction=eta)
end

function _state_failure(n)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN,
            Sres_J_mol_K=NaN, Sres_TP_J_mol_K=NaN,
            Gres_J_mol=NaN, lnphi=fill(NaN, n),
            packing_fraction=NaN, converged=false)
end

# For a binary, da/dx on the normalized composition line equals
# the difference of the unconstrained partial derivatives in A.33.
# Projection back onto each component gives x2*da/dx and -x1*da/dx.
function _lnphi(a::Jet, x, Z, n)
    common = a.v + (Z - 1.0) - log(Z)
    n == 1 && return [common]
    return [common + x[2] * a.c, common - x[1] * a.c]
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Calculate a homogeneous state at specified temperature and pressure.
`phase` is `"stable"`, `"vapor"` or `"liquid"`.

`Sres_J_mol_K` is the residual entropy relative to an ideal gas at the
same temperature and molar density. `Sres_TP_J_mol_K` uses an ideal gas
at the same temperature and pressure. `lnphi` contains natural logarithms.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, fractions, mix = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "Pressure")
    mass = _molar_mass(molar_mass_g_mol, fractions, mix.n)

    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))

    curve = _isotherm(T, fractions, mix)
    rho = _select_density(curve, T, P, phase)
    isfinite(rho) && rho > 0.0 || return _state_failure(mix.n)

    xcurve = _composition_curve(T, fractions, mix)
    tcurve = _temperature_curve(T, fractions, mix)
    ax = _at_density(xcurve, rho)
    at = _at_density(tcurve, rho)

    _finite_jet(ax) && _finite_jet(at) || return _state_failure(mix.n)

    RT = R * T
    Z = P / (rho * RT)
    isfinite(Z) && Z > 0.0 || return _state_failure(mix.n)

    # at.c = T (partial alpha / partial T) at fixed rho and composition.
    A = RT * ax.v
    H = RT * (-at.c + (Z - 1.0))
    Sv = R * (-at.c - ax.v)
    Sp = Sv + R * log(Z)
    G = RT * (ax.v + (Z - 1.0) - log(Z))
    lnphi = _lnphi(ax, fractions, Z, mix.n)

    all(isfinite, (A, H, Sv, Sp, G, rho * mass)) &&
        all(isfinite, lnphi) || return _state_failure(mix.n)

    return (rho_mol_m3=rho,
            rho_kg_m3=rho * mass,
            Z=Z,
            Ares_J_mol=A,
            Hres_J_mol=H,
            Sres_J_mol_K=Sv,
            Sres_TP_J_mol_K=Sp,
            Gres_J_mol=G,
            lnphi=lnphi,
            packing_fraction=rho * curve.pack,
            converged=true)
end