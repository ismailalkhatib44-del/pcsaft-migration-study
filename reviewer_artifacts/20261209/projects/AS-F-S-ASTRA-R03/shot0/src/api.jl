"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT at a prescribed molar density. Zero density is
allowed and returns the exact ideal-gas limit. Negative calculated pressures
are possible on nonphysical or metastable portions of an isotherm.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be a real scalar"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(DomainError(rho_mol_m3, "molar density must be finite and nonnegative"))
    p = _model(m, sigma_A, epsilon_K, kij)
    composition = _composition(x, length(p.m))
    s = _core(T, rho, composition, p)
    pressure = rho * R * T * s.Z
    ares = R * T * s.a
    ok = isfinite(pressure) && isfinite(s.Z) && isfinite(ares)
    return (
        P_Pa=pressure,
        Z=s.Z,
        Ares_J_mol=ares,
        eta=s.eta,
        converged=ok
    )
end

function _failed_state(n, message)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        converged=false,
        message=message
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Homogeneous state using "vapor", "liquid", or "stable" density selection.

Sres_J_mol_K is the residual entropy relative to the ideal gas at the SAME
temperature and density, matching the supplied public reference table.
Sres_TP_J_mol_K instead uses the same temperature and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    pressure = _positive(P_Pa, "pressure")
    p = _model(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    composition = _composition(x, n)
    masses = _masses(molar_mass_g_mol, n)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    choice = lowercase(String(phase))
    choice in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, pressure, composition, p)
    isempty(roots) &&
        return _failed_state(n, "no mechanically stable density root converged")

    if choice == "vapor"
        rho = first(roots)
    elseif choice == "liquid"
        rho = last(roots)
    else
        gibbs = Float64[]
        for candidate in roots
            state = _core(T, candidate, composition, p)
            push!(gibbs, state.a + state.Z - 1.0 - log(state.Z))
        end
        rho = roots[argmin(gibbs)]
    end

    state, chemical = _chemical(T, rho, composition, p)
    state.Z > 0.0 ||
        return _failed_state(n, "selected density has nonpositive compressibility")
    aT = _core(D1(T, 1.0), rho, composition, p).a.d
    ares = R * T * state.a
    ures = -R * T^2 * aT
    hres = ures + R * T * (state.Z - 1.0)
    sres_tv = -R * (state.a + T * aT)
    sres_tp = sres_tv + R * log(state.Z)
    gres = R * T * (state.a + state.Z - 1.0 - log(state.Z))
    lnphi = chemical .- log(state.Z)
    calculated_pressure = rho * R * T * state.Z
    mass_density = rho * sum(composition .* masses) / 1000.0
    pressure_error = abs(calculated_pressure - pressure)
    ok = all(isfinite, (rho, state.Z, ares, ures, hres,
                        sres_tv, sres_tp, gres, mass_density)) &&
         all(isfinite, lnphi) &&
         pressure_error <= max(2.0e-6, 2.0e-8 * pressure)

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=mass_density,
        Z=state.Z,
        Ares_J_mol=ares,
        Ures_J_mol=ures,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres_tv,
        Sres_TP_J_mol_K=sres_tp,
        Gres_J_mol=gres,
        lnphi=lnphi,
        P_Pa=calculated_pressure,
        eta=state.eta,
        density_roots_mol_m3=roots,
        pressure_residual_Pa=calculated_pressure - pressure,
        converged=ok,
        message=ok ? "homogeneous state converged" : "state verification failed"
    )
end