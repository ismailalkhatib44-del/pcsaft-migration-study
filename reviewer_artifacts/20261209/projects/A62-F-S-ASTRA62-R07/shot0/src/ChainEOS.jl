module ChainEOS

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const CS_STEP = 1.0e-20

include("model.jl")
include("density.jl")
include("equilibrium.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT equation at fixed molar
density. The zero-density limit is supported.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _realvalue(rho_mol_m3, "molar density")
    rho >= 0.0 || throw(ArgumentError("molar density must be nonnegative"))
    f, xx = _inputs(x, m, sigma_A, epsilon_K, kij)
    s = _mixture(f, T, xx)
    eta = rho * s.b
    eta <= ETA_MAX || throw(DomainError(eta, "packing fraction exceeds close packing"))
    a = _helmholtz(s, eta)
    Z = 1.0 + _zres(s, eta)
    P = rho * R * T * Z
    A = R * T * a
    all(isfinite, (P, Z, A)) || error("nonfinite equation-of-state result")
    return (P_Pa=P, Z=Z, Ares_J_mol=A, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Find the requested homogeneous density root and evaluate residual properties
and logarithmic fugacity coefficients. Phase is "stable", "vapor" or "liquid".
Sres_J_mol_K uses the ideal gas at equal temperature and molar volume.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    f, xx = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _positive_vector(molar_mass_g_mol, length(xx), "molar mass")
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))

    s = _mixture(f, T, xx)
    p = P / (R * T)
    roots = _roots(s, p)
    isempty(roots) && error("no mechanically stable density root within the packing limit")

    eta = roots[1]
    if phase == "liquid"
        eta = roots[end]
    elseif phase == "stable"
        best = Inf
        for e in roots
            z = p * s.b / e
            g = _helmholtz(s, e) + z - 1.0 - log(z)
            if g < best
                best = g
                eta = e
            end
        end
    end

    rho = eta / s.b
    Z = p / rho
    a = _helmholtz(s, eta)
    # Differentiate at fixed molar density, including the changing diameter.
    st = _mixture(f, complex(T, CS_STEP), xx)
    aT = imag(_helmholtz(st, rho * st.b)) / CS_STEP
    A = R * T * a
    H = R * T * (Z - 1.0 - T * aT)
    S = -R * (a + T * aT)
    g = a + Z - 1.0 - log(Z)

    if length(xx) == 1
        lnphi = [g]
    else
        sx = _composition_mixture(f, T, xx)
        ax = imag(_helmholtz(sx, rho * sx.b)) / CS_STEP
        lnphi = [g + xx[2] * ax, g - xx[1] * ax]
    end

    M = sum(xx[i] * masses[i] for i in eachindex(xx))
    massrho = rho * M * 1.0e-3
    all(isfinite, (rho, Z, A, H, S, massrho)) && all(isfinite, lnphi) ||
        error("nonfinite homogeneous state properties")
    return (rho_mol_m3=rho, rho_kg_m3=massrho, Z=Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=S + R * log(Z),
            lnphi=lnphi, converged=true)
end

end