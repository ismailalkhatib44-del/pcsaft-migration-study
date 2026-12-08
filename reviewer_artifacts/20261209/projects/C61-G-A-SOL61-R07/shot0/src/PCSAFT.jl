module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const KB = R / AVOGADRO
const NUMBER_DENSITY_PER_MOLAR = AVOGADRO * 1e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1e-10)
const COMPLEX_STEP = 1e-20

include("helmholtz.jl")
include("solvers.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density.
Density may be zero. Returns pressure in Pa, total Z, residual molar
Helmholtz energy in J/mol, and a convergence flag.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    model = _model(m, sigma_A, epsilon_K, kij)
    composition = _composition(x, length(model.m))
    density = Float64(rho_mol_m3)
    isfinite(density) && density >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    pack = _prepare(T, composition, model)
    rho = density * NUMBER_DENSITY_PER_MOLAR
    eta = rho * pack.c[4]
    isfinite(eta) && 0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below $(ETA_MAX)"))
    P, Z = _pressure_pack(pack, rho)
    a = _ares_pack(pack, rho)
    ok = all(isfinite, (P, Z, a))
    return (
        P_Pa = P,
        Z = Z,
        Ares_J_mol = R * T * a,
        converged = ok,
        eta = eta,
        mechanically_stable = ok && _dpeta(pack, eta) > 0,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Homogeneous state at positive temperature and pressure.
`phase` selects "vapor", "liquid", or "stable". Vapor and liquid select
the lowest and highest mechanically stable density roots; stable selects
the root with the lowest Gibbs energy at the supplied composition.

Sres_J_mol_K uses the fixed-density entropy convention of the public table.
Sres_TP_J_mol_K uses the same-pressure ideal-gas reference in Appendix A.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    composition = _composition(x, n)
    masses = _masses(molar_mass_g_mol, n)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    branch = lowercase(String(phase))
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    pack = _prepare(T, composition, model)
    context = _root_context(pack)
    roots = _density_roots(context, P)
    isempty(roots) && return _failed_state(n, "no admissible stable density root")

    eta = if branch == "vapor"
        first(roots)
    elseif branch == "liquid"
        last(roots)
    else
        scores = map(roots) do e
            rho = e / pack.c[4]
            _, Z = _pressure_pack(pack, rho)
            Z > 0 ? _ares_pack(pack, rho) + Z - 1 - log(Z) : Inf
        end
        roots[argmin(scores)]
    end

    state = _at_eta(pack, eta)
    state === nothing &&
        return _failed_state(n, "nonfinite thermodynamic properties")

    rho = eta / pack.c[4]
    aT = imag(_ares(T + im * COMPLEX_STEP, rho, composition, model)) /
         COMPLEX_STEP
    zr = state.Z - 1
    A = R * T * state.a
    H = R * T * (zr - T * aT)
    SV = R * (-state.a - T * aT)
    SP = SV + R * log(state.Z)
    G = R * T * (state.a + zr - log(state.Z))
    residual = (state.P - P) / P

    ok = all(isfinite, (A, H, SV, SP, G, residual)) &&
         abs(state.P - P) <= max(1e-5, 1e-8 * P)
    ok || return _failed_state(n, "state calculation did not meet its residual tolerance")

    return (
        rho_mol_m3 = state.rho_mol_m3,
        rho_mass_kg_m3 = state.rho_mol_m3 * sum(composition .* masses) / 1000,
        Z = state.Z,
        Ares_J_mol = A,
        Hres_J_mol = H,
        Sres_J_mol_K = SV,
        Sres_TP_J_mol_K = SP,
        Gres_J_mol = G,
        lnphi = state.lnphi,
        converged = true,
        eta = eta,
        pressure_residual = residual,
        message = "converged",
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary liquid-vapor coexistence using explicit parameters.
Returns pressure, vapor composition, both phase densities, and convergence.
Pure endpoints of a binary composition are supported.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    model = _model(m, sigma_A, epsilon_K, kij)
    length(model.m) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)
    context = _root_context(_prepare(T, x, model))

    if x[1] == 0 || x[2] == 0
        active = x[1] > 0 ? 1 : 2
        result = _pure_bubble(context, active)
        return result === nothing ?
            _failed_bubble("no distinct pure-endpoint coexistence found") :
            _bubble_result(result, x)
    end

    pack = context.pack
    scale = KB * T * 1e30 / pack.c[4]
    lower_turn = length(context.nodes) > 2 ?
        max(0.0, context.pressures[end - 1]) : 0.0
    floorP = max(scale * 1e-12, lower_turn * (1 + 1e-7))
    seedP = max(scale * 1e-6, lower_turn * 1.002 + scale * 1e-8)
    liquid = _phase_at(context, seedP, "liquid")
    liquid === nothing &&
        return _failed_bubble("could not initialize a liquid density branch")

    logq1 = log(x[1]) + liquid.lnphi[1] + log(seedP)
    logq2 = log(x[2]) + liquid.lnphi[2] + log(seedP)
    logP0 = _logsum2(logq1, logq2)
    w0 = logq1 - logq2
    logP0 = max(logP0, log(max(floorP * 1.01, seedP)))
    xlogit = log(x[1]) - log(x[2])

    # Starts depend on the model's calculated liquid fugacities, not names
    # or reference rows. Additional starts cover poorly conditioned branches.
    pressure_factors = (1.0, 0.75, 1.25, 0.5, 1.75, 0.25, 2.5)
    composition_starts = (w0, w0 + 1.5, w0 - 1.5,
                          xlogit + 3.0, xlogit - 3.0)
    for factor in pressure_factors
        lp = max(logP0 + log(factor), log(floorP * 1.01))
        for w in composition_starts
            result = _bubble_newton(context, (lp, clamp(w, -600.0, 600.0)))
            result === nothing && continue
            return _bubble_result(result, result.y)
        end
    end
    return _failed_bubble("no distinct liquid-vapor solution met the residual tolerance")
end

function _failed_state(n, message)
    return (
        rho_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        Sres_TP_J_mol_K = NaN,
        Gres_J_mol = NaN,
        lnphi = fill(NaN, n),
        converged = false,
        eta = NaN,
        pressure_residual = NaN,
        message = message,
    )
end

function _failed_bubble(message)
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false,
        message = message,
    )
end

function _bubble_result(result, y)
    return (
        P_Pa = result.P,
        y_vapor = collect(y) ./ sum(y),
        rho_liquid_mol_m3 = result.L.rho_mol_m3,
        rho_vapor_mol_m3 = result.V.rho_mol_m3,
        converged = true,
        pressure_residual_liquid = (result.L.P - result.P) / result.P,
        pressure_residual_vapor = (result.V.P - result.P) / result.P,
        fugacity_residual = collect(result.r),
        message = "converged",
    )
end

end