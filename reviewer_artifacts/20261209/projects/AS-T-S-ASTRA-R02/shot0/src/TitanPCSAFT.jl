module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0))
const ETA_SEARCH = ETA_LIMIT * (1.0 - 1.0e-10)
const COMPLEX_STEP = 1.0e-20

"""
A numerical calculation did not establish a valid converged solution.
Invalid user inputs instead raise ArgumentError.
"""
struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

include("model.jl")
include("roots.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at specified temperature and molar density.
Return pressure in Pa, total Z, residual molar Helmholtz energy in J/mol,
packing fraction, and convergence status.

Zero density returns the ideal-gas limit. Negative pressures on homogeneous
unstable or metastable isotherm segments are retained.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _nonnegative(rho_mol_m3, "molar density")
    xx, parameters = _parameters(x, m, sigma_A, epsilon_K, kij)
    c = _prepare(T, xx, parameters)
    _check_density(rho, c)
    q = _at_density(rho, c)
    pressure = rho * R * T * q.Z
    ares = R * T * q.a
    all(isfinite, (pressure, q.Z, ares)) ||
        throw(ConvergenceError("Nonfinite fixed-density EOS result."))
    return (P_Pa=pressure, Z=q.Z, Ares_J_mol=ares,
            eta=rho*c.vol, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects the smallest molar Gibbs energy among those roots.

`Sres_J_mol_K` uses the ideal gas at the same T and molar density, matching
the supplied public reference table. `Sres_TP_J_mol_K` additionally provides
the departure relative to the ideal gas at the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xx, parameters = _parameters(x, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(xx))
    ph = _phase_name(phase)
    c = _prepare(T, xx, parameters)
    turns = _spinodals(c)
    roots = _density_roots(c, P, turns)
    rho = _select_root(c, P, roots, ph)
    q = _root_values(c, P, rho)
    lnphi = _lnphi(T, rho, xx, parameters, q)
    derivative_T = imag(_ares(complex(T, COMPLEX_STEP),
                              rho, xx, parameters)) / COMPLEX_STEP

    ares = R * T * q.a
    hres = R * T * (q.Z - 1.0 - T*derivative_T)
    sres = R * (-q.a - T*derivative_T)
    sres_TP = sres + R*log(q.Z)
    gres = R*T*(q.a + q.Z - 1.0 - log(q.Z))
    rho_mass = rho * sum(xx .* mass) / 1000.0
    all(isfinite, (ares, hres, sres, sres_TP, gres, rho_mass)) &&
        all(isfinite, lnphi) ||
        throw(ConvergenceError("Nonfinite thermodynamic state result."))

    return (rho_mol_m3=rho, rho_kg_m3=rho_mass, Z=q.Z,
            Ares_J_mol=ares, Hres_J_mol=hres, Sres_J_mol_K=sres,
            Sres_TP_J_mol_K=sres_TP, Gres_J_mol=gres,
            lnphi=lnphi, eta=rho*c.vol, P_Pa=P, T_K=T,
            mechanically_stable=true, density_root_count=length(roots),
            converged=true)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find a binary isothermal bubble point by equality of component fugacities
and pressure between distinct liquid and vapor density roots.

Pure-composition endpoints use a saturation calculation. Invalid inputs
raise ArgumentError. Failure to establish coexistence returns
`converged=false`, NaN numerical outputs, and a diagnostic message.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    xx, parameters = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components."))
    _masses(molar_mass_g_mol, 2)
    try
        return _bubble_point(T, xx, parameters)
    catch err
        if err isa ConvergenceError || err isa DomainError
            return _bubble_failure(sprint(showerror, err))
        end
        rethrow()
    end
end

end