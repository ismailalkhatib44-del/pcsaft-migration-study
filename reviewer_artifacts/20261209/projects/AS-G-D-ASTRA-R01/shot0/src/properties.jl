function _failed_state(n, message)
    (rho_mol_m3=NaN, mass_density_kg_m3=NaN, P_Pa=NaN,
     Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN,
     Sres_J_mol_K=NaN, Sres_Trho_J_mol_K=NaN,
     Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
     lnphi=fill(NaN, n), packing_fraction=NaN,
     converged=false, message=message)
end

function _properties(p, eta, ctx)
    P, Z = _eos_eta(ctx, eta)
    isfinite(P) && isfinite(Z) && P > 0.0 && Z > 0.0 || return nothing
    rho = eta / (NUMBER_DENSITY_FACTOR * ctx.c[4])

    # Coordinates: T, molar density, unconstrained x1, unconstrained x2.
    tj = _seed(p.T, Val(4), 1)
    rj = _seed(rho, Val(4), 2)
    xj = [_seed(p.x[i], Val(4), i + 2) for i in eachindex(p.x)]
    cj = _context(tj, xj, p.m, p.sigma, p.epsilon, p.kij)
    aj = _a_eta(cj, rj * NUMBER_DENSITY_FACTOR * cj.c[4])
    isfinite(aj) || return nothing

    a = aj.v
    at = aj.d[1]
    ax = [aj.d[i + 2] for i in eachindex(p.x)]
    weighted_ax = sum(p.x[i] * ax[i] for i in eachindex(p.x))
    logz = log(Z)
    grt = a + Z - 1.0 - logz
    lnphi = [grt + ax[i] - weighted_ax for i in eachindex(p.x)]

    A = R * p.T * a
    H = R * p.T * (-p.T * at + Z - 1.0)
    S_trho = R * (-p.T * at - a)
    S_tp = S_trho + R * logz
    G = R * p.T * grt
    mass_density = rho * sum(p.x .* p.mass) * 1.0e-3

    all(isfinite, (rho, A, H, S_trho, S_tp, G, mass_density)) ||
        return nothing
    all(isfinite, lnphi) || return nothing

    (rho_mol_m3=rho, mass_density_kg_m3=mass_density, P_Pa=P,
     Z=Z, Ares_J_mol=A, Hres_J_mol=H,
     Sres_J_mol_K=S_trho, Sres_Trho_J_mol_K=S_trho,
     Sres_TP_J_mol_K=S_tp, Gres_J_mol=G,
     lnphi=lnphi, packing_fraction=eta,
     converged=true, message="converged")
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous pressure and residual Helmholtz energy at fixed molar
density. Composition is normalized at the public boundary. Zero density
returns the exact ideal-gas limit. Negative pressures on an EOS isotherm
are valid fixed-density evaluations; no fugacity logarithm is taken here.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    p = _parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real number"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))

    ctx = _context(p)
    eta = rho * NUMBER_DENSITY_FACTOR * ctx.c[4]
    isfinite(eta) && 0.0 <= eta < ETA_LIMIT ||
        throw(ArgumentError("density exceeds the physical packing domain"))
    P, Z = _eos_eta(ctx, eta)
    A = R * p.T * _a_eta(ctx, eta)
    ok = all(isfinite, (P, Z, A))
    (P_Pa=P, Z=Z, Ares_J_mol=A, packing_fraction=eta,
     converged=ok, message=ok ? "evaluated" : "nonfinite EOS evaluation")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable density root. `phase` is "vapor", "liquid",
or "stable". Stable selects minimum homogeneous Gibbs energy at fixed
composition. With a single root both explicit phase labels select it.

`Sres_J_mol_K` is the T,rho reference residual entropy matching the supplied
public values. `Sres_TP_J_mol_K` is the T,P reference residual entropy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    P = _positive_scalar(P_Pa, "pressure")
    p = _parameters(T_K, x, m, sigma_A, epsilon_K, kij;
                    masses=molar_mass_g_mol)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    label = lowercase(String(phase))
    label in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    ctx = _context(p)
    iso = _isotherm(ctx)
    iso === nothing &&
        return _failed_state(length(p.x), "nonfinite isotherm")
    eta = _phase_eta(iso, P, Symbol(label))
    eta === nothing &&
        return _failed_state(length(p.x), "no converged mechanically stable density root")
    result = _properties(p, eta, ctx)
    result === nothing &&
        return _failed_state(length(p.x), "nonfinite thermodynamic properties")
    abs(result.P_Pa - P) <= _pressure_tolerance(P) ||
        return _failed_state(length(p.x), "pressure closure failed")
    result
end