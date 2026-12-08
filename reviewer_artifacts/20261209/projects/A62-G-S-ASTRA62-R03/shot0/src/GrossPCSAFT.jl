module GrossPCSAFT

export evaluate_pressure, evaluate_state, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_FACTOR = NA * 1.0e-30
const PACK_FACTOR = (Float64(pi) / 6.0) * NUMBER_FACTOR
const ETA_MAX = Float64(pi) / (3.0 * sqrt(2.0))

include("derivatives.jl")
include("model.jl")
include("density.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at specified temperature and molar
density. Returns pressure in Pa, total compressibility, and residual
molar Helmholtz energy in J/mol. Zero density uses the ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K, "temperature")
    rho = finite_number(rho_mol_m3, "molar density")
    rho >= 0.0 || throw(ArgumentError("Molar density cannot be negative"))
    f, composition = inputs(x, m, sigma_A, epsilon_K, kij)
    c = prepare(f, T, composition)
    eta = rho * c.volume
    check_packing(eta)
    a = density_energy(c, eta)
    Z = 1.0 + a.d
    P = rho * R * T * Z
    A = R * T * a.v
    all(isfinite, (P, Z, A)) || error("Nonfinite fixed-density result")
    return (P_Pa=P, Z=Z, Ares_J_mol=A, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve for a homogeneous state. The phase selector is "vapor", "liquid",
or "stable". The stable selector minimizes molar Gibbs energy among
mechanically stable density roots at the supplied composition.

Sres_J_mol_K uses the ideal-gas reference at the same temperature and
density. Sres_TP_J_mol_K uses the same temperature and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive(T_K, "temperature")
    P = positive(P_Pa, "pressure")
    f, composition = inputs(x, m, sigma_A, epsilon_K, kij)
    masses = positive_vector(molar_mass_g_mol, length(composition), "molar mass")
    phase in ("stable", "liquid", "vapor") ||
        throw(ArgumentError("Phase must be stable, liquid, or vapor"))

    c = prepare(f, T, composition)
    target = P * c.volume / (R * T)
    roots = density_roots(c, target)
    isempty(roots) && error("No mechanically stable density root found")

    eta = roots[1]
    if phase == "liquid"
        eta = roots[end]
    elseif phase == "stable" && length(roots) > 1
        best = Inf
        for e in roots
            z = target / e
            gr = helmholtz(c, e) + z - 1.0 - log(z)
            if gr < best
                best = gr
                eta = e
            end
        end
    end

    rho = eta / c.volume
    Z = P / (rho * R * T)
    Z > 0.0 && isfinite(Z) || error("Invalid compressibility at density root")
    a = density_energy(c, eta)
    abs(1.0 + a.d - Z) <= 2.0e-8 * max(1.0, abs(Z)) ||
        error("Density root failed its pressure consistency check")

    # The seeded temperature derivative is T * da/dT at fixed molar density.
    ct = prepare(f, Jet(T, T, 0.0), composition)
    at = helmholtz(ct, rho * ct.volume)
    RT = R * T
    A = RT * a.v
    H = RT * (Z - 1.0 - at.d)
    S = -R * (a.v + at.d)
    STP = S + R * log(Z)
    G = RT * (a.v + Z - 1.0 - log(Z))

    common = a.v + Z - 1.0 - log(Z)
    if length(composition) == 1
        lnphi = [common]
    else
        g = composition_energy(f, T, composition, rho).d
        lnphi = [common + composition[2] * g,
                 common - composition[1] * g]
    end
    mixture_mass = sum(composition[i] * masses[i] for i in eachindex(composition))
    mass_density = rho * mixture_mass * 1.0e-3

    all(isfinite, (rho, Z, A, H, S, STP, G, mass_density)) &&
        all(isfinite, lnphi) || error("Nonfinite homogeneous-state result")

    return (rho_mol_m3=rho, rho_kg_m3=mass_density, P_Pa=P, Z=Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=STP, Gres_J_mol=G,
            lnphi=lnphi, converged=true)
end

end