module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = R / AVOGADRO
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_LIMIT = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)
const COMPLEX_STEP = 1.0e-20

include("core.jl")
include("density.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at specified temperature and molar density.
Density may be zero. A finite negative calculated pressure is an EOS result,
not a declaration of mechanical stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _nonnegative(rho_mol_m3, "molar density")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    r = rho * NUMBER_DENSITY_FACTOR
    eta = r * _moments(T, xx, p).c3
    if !isfinite(eta) || eta >= ETA_LIMIT
        throw(DomainError(eta, "packing fraction must be below $(ETA_LIMIT)"))
    end
    q = _helmholtz(T, r, xx, p)
    pressure = R * T * rho * q.Z
    energy = R * T * q.a
    ok = all(isfinite, (pressure, q.Z, energy))
    return (
        P_Pa = pressure,
        Z = q.Z,
        Ares_J_mol = energy,
        converged = ok,
        message = ok ? "EOS evaluated at specified density." :
                       "Nonfinite EOS result."
    )
end

function _failed_state(n, message)
    return (
        rho_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        P_Pa = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        Sres_TP_J_mol_K = NaN,
        Gres_J_mol = NaN,
        lnphi = fill(NaN, n),
        converged = false,
        message = message
    )
end

function _state_result(T, rho, x, p, masses)
    q = _helmholtz(T, rho * NUMBER_DENSITY_FACTOR, x, p)
    if !all(isfinite, (q.a, q.Z)) || q.Z <= 0.0
        return _failed_state(length(x), "Invalid compressibility at density root.")
    end
    lnphi = _lnphi(T, rho, x, p, q)
    hT = COMPLEX_STEP * T
    ac = _helmholtz(complex(T, hT),
                    rho * NUMBER_DENSITY_FACTOR, x, p).a
    aT = imag(ac) / hT
    A = R * T * q.a
    H = R * T * (-T * aT + q.Z - 1.0)
    Srho = R * (-T * aT - q.a)
    STP = Srho + R * log(q.Z)
    G = R * T * (q.a + q.Z - 1.0 - log(q.Z))
    P = R * T * rho * q.Z
    massrho = rho * sum(x .* masses) / 1000.0
    ok = all(isfinite, (rho, massrho, P, q.Z, A, H, Srho, STP, G)) &&
         all(isfinite, lnphi)
    if !ok
        return _failed_state(length(x), "Nonfinite thermodynamic property.")
    end
    return (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = massrho,
        P_Pa = P,
        Z = q.Z,
        Ares_J_mol = A,
        Hres_J_mol = H,
        Sres_J_mol_K = Srho,
        Sres_TP_J_mol_K = STP,
        Gres_J_mol = G,
        lnphi = lnphi,
        converged = true,
        message = "Converged homogeneous state."
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a homogeneous density root. `phase` is "stable", "vapor", or "liquid".
Stable means minimum Gibbs energy among mechanically stable homogeneous
roots at the supplied composition.

`Sres_J_mol_K` uses the fixed-temperature, fixed-density ideal-gas reference
indicated by the supplied public table. `Sres_TP_J_mol_K` is the residual
entropy with the ideal gas at the same temperature and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    xx = _composition(x, n)
    masses = _masses(molar_mass_g_mol, n)
    if !(phase isa AbstractString) ||
       !(phase in ("stable", "vapor", "liquid"))
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    end

    ctx = _density_context(T, xx, p)
    branches = _stable_branches(ctx)
    roots = _density_roots(ctx, P, branches)
    if isempty(roots)
        return _failed_state(n, "No converged mechanically stable density root.")
    end

    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        energies = [
            _gibbs_reduced(_helmholtz(T, e / ctx.c3, xx, p))
            for e in roots
        ]
        roots[argmin(energies)]
    end
    rho = eta / (ctx.c3 * NUMBER_DENSITY_FACTOR)
    return _state_result(T, rho, xx, p, masses)
end

end