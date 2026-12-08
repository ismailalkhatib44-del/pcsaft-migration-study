module ChainSAFT

export evaluate_pressure, evaluate_state, bubble_point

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

Evaluate the homogeneous PC-SAFT equation at a prescribed molar density.
Pressure is in Pa and residual molar Helmholtz energy is in J/mol.
The zero-density result is the analytical ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, par, n = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _finite_number(rho_mol_m3, "molar density")
    rho >= 0.0 || throw(ArgumentError("molar density must be nonnegative"))
    g = _mixture(T, xx, par)
    eta = rho * g.b
    eta <= ETA_MAX || throw(DomainError(eta, "packing fraction exceeds close packing"))

    if rho == 0.0
        return (P_Pa=0.0, Z=1.0, Ares_J_mol=0.0, converged=true)
    end

    z = 1.0 + _zres(g, eta)
    a = _energy(g, eta)
    p = rho * R * T * z
    ok = isfinite(z) && isfinite(a) && isfinite(p)
    return (P_Pa=p, Z=z, Ares_J_mol=R*T*a, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Solve for a homogeneous state. The phase selector is "stable", "liquid",
or "vapor". The stable selection minimizes molar Gibbs energy among
mechanically stable homogeneous density roots at the given composition.

`Sres_J_mol_K` uses the equal-temperature, equal-density ideal-gas reference.
`Sres_TP_J_mol_K` supplies the equal-temperature, equal-pressure departure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, par, n = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    masses = _positive_vector(molar_mass_g_mol, n, "molar mass")
    p = _positive_number(P_Pa, "pressure")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    phase in ("stable", "liquid", "vapor") ||
        throw(ArgumentError("phase must be stable, liquid, or vapor"))

    g = _mixture(T, xx, par)
    target = p / (R*T)
    roots = _density_roots(g, target)
    isempty(roots) && error("no mechanically stable density root within close packing")

    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        best = first(roots)
        bestg = Inf
        for e in roots
            ztrial = target * g.b / e
            gres = _energy(g, e) + ztrial - 1.0 - log(ztrial)
            if gres < bestg
                bestg = gres
                best = e
            end
        end
        best
    end

    rho = eta / g.b
    z = target / rho
    a = _energy(g, eta)
    at = _temperature_derivative(T, xx, par, rho)
    rt = R*T
    hres = rt * (z - 1.0 - T*at)
    sres = -R * (a + T*at)
    gred = a + z - 1.0 - log(z)

    if n == 1
        lnphi = [gred]
        mw = masses[1]
    else
        ax, zx = _composition_derivatives(T, xx, par, rho)
        lnphi = [gred + xx[2]*ax, gred - xx[1]*ax]
        mw = xx[1]*masses[1] + xx[2]*masses[2]
    end

    rho_mass = 0.001 * mw * rho
    residual = _reduced_pressure(g, eta) - target*g.b
    ok = isfinite(rho) && isfinite(z) && z > 0.0 &&
         isfinite(a) && isfinite(hres) && isfinite(sres) &&
         all(isfinite, lnphi) &&
         abs(residual) <= 2.0e-10 * abs(target*g.b) +
                          2.0e-13 * max(1.0, g.mbar)

    return (rho_mol_m3=rho, rho_kg_m3=rho_mass, Z=z,
            Ares_J_mol=rt*a, Hres_J_mol=hres,
            Sres_J_mol_K=sres, Sres_TP_J_mol_K=sres + R*log(z),
            Gres_J_mol=rt*gred, lnphi=lnphi, converged=ok)
end

end