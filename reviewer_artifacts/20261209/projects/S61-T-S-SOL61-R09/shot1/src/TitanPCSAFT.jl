module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM_CUBED = 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

include("model.jl")
include("solvers.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT equation at fixed molar density.
External units are K, mol/m³, Pa and J/mol; segment diameters are in Å.
Zero density returns the ideal-gas limit. Negative calculated pressures
are permitted for homogeneous points on the equation-of-state surface.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _nonnegative(rho_mol_m3, "molar density")
    xv, mv, sv, ev, kv = _inputs(x, m, sigma_A, epsilon_K, kij)
    ctx = _context(T, xv, mv, sv, ev, kv)
    rho * ctx.c3 < ETA_MAX ||
        throw(DomainError(rho, "packing fraction reaches or exceeds closest packing"))
    q = _core(rho, ctx)
    P = rho * R * T * q.Z
    A = R * T * q.a
    all(isfinite, (P, q.Z, A)) ||
        error("PC-SAFT evaluation produced nonfinite values")
    return (P_Pa=P, Z=q.Z, Ares_J_mol=A, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects the root with the lowest molar Gibbs energy at fixed x.
`Sres_J_mol_K` uses an ideal gas at the same temperature and molar density,
matching the supplied public entropy convention. `Sres_PT_J_mol_K` uses
an ideal gas at the same temperature and pressure, as in Appendix A.47.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xv, mv, sv, ev, kv = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xv))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("unknown phase: $phase"))
    ctx = _context(T, xv, mv, sv, ev, kv)
    spins = _spinodals(ctx, T)
    roots = _etas_at_pressure(ctx, T, P, spins)
    isempty(roots) &&
        error("no mechanically stable density root below closest packing")
    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        energies = [_gibbs_reduced(e / ctx.c3, ctx) for e in roots]
        roots[argmin(energies)]
    end
    rho = eta / ctx.c3
    q, mu = _chemical(T, rho, xv, mv, sv, ev, kv, ctx)
    q.Z > 0.0 || error("selected state has nonpositive compressibility")

    # Complex-step differentiation of reduced Helmholtz energy at fixed
    # number density and composition; kij is fixed, as specified by the API.
    ht = 1.0e-20 * max(T, 1.0)
    ctx_t = _context(complex(T, ht), xv, mv, sv, ev, kv)
    aT = imag(_core(rho, ctx_t).a) / ht
    lnZ = log(q.Z)
    A = R * T * q.a
    H = R * T * (-T * aT + q.Z - 1.0)
    # At fixed density, Sres = -(partial Ares / partial T)_rho,x.
    # A.47 converts this to the same-pressure ideal-gas reference.
    S = R * (-T * aT - q.a)
    S_PT = S + R * lnZ
    lnphi = mu .- lnZ
    Pcalc = rho * R * T * q.Z
    finite = all(isfinite, (rho, q.Z, A, H, S, S_PT)) && all(isfinite, lnphi)
    finite || error("state properties are nonfinite")
    converged = abs(Pcalc - P) <= max(1.0e-6, 1.0e-8 * P)
    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xv .* masses) / 1000.0,
            Z=q.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, Sres_PT_J_mol_K=S_PT,
            lnphi=lnphi, mu_res_RT=mu,
            eta=eta, P_Pa=Pcalc, converged=converged)
end

end