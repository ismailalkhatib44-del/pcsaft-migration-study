module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_FACTOR = AVOGADRO * 1.0e-30
const PI6 = Float64(pi) / 6.0
const ETA_CLOSE = Float64(pi) / (3.0 * sqrt(2.0))
const ETA_UPPER = ETA_CLOSE * (1.0 - 1.0e-10)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    sigma3::Matrix{Float64}
    epsilonij::Matrix{Float64}
end

function _positive_number(value, label; allow_zero=false)
    value isa Real || throw(ArgumentError("$label must be a real number"))
    result = Float64(value)
    isfinite(result) || throw(ArgumentError("$label must be finite"))
    valid = allow_zero ? result >= 0.0 : result > 0.0
    valid || throw(ArgumentError(
        allow_zero ? "$label must be nonnegative" : "$label must be positive"))
    return result
end

function _real_vector(values, label)
    values isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$label must contain real numbers"))
    result = Float64[Float64(v) for v in values]
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain finite numbers"))
    return result
end

function _inputs(x, m, sigma, epsilon, kij; masses=nothing)
    xv = _real_vector(x, "x")
    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    mv = _real_vector(m, "m")
    sv = _real_vector(sigma, "sigma_A")
    ev = _real_vector(epsilon, "epsilon_K")
    for (values, label) in ((mv, "m"), (sv, "sigma_A"), (ev, "epsilon_K"))
        length(values) == n ||
            throw(ArgumentError("$label must have the same length as x"))
        all(v -> v > 0.0, values) ||
            throw(ArgumentError("$label must contain positive values"))
    end

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            tolerance = 1.0e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i]))
            abs(kv[i, j] - kv[j, i]) <= tolerance ||
                throw(ArgumentError("kij must be symmetric"))
            value = 0.5 * kv[i, j] + 0.5 * kv[j, i]
            kv[i, j] = value
            kv[j, i] = value
        end
    end

    massv = nothing
    if masses !== nothing
        massv = _real_vector(masses, "molar_mass_g_mol")
        length(massv) == n ||
            throw(ArgumentError("molar masses must have the same length as x"))
        all(v -> v > 0.0, massv) ||
            throw(ArgumentError("molar masses must be positive"))
    end

    sigma3 = zeros(n, n)
    epsilonij = zeros(n, n)
    for i in 1:n, j in 1:n
        sigma3[i, j] = (0.5 * sv[i] + 0.5 * sv[j])^3
        epsilonij[i, j] = i == j ? ev[i] :
            (1.0 - kv[i, j]) * sqrt(ev[i]) * sqrt(ev[j])
    end
    all(v -> isfinite(v) && v > 0.0, sigma3) ||
        throw(ArgumentError("segment diameters exceed the numerical range"))
    all(isfinite, epsilonij) ||
        throw(ArgumentError("mixed energies exceed the numerical range"))

    return Model(mv, sv, ev, kv, sigma3, epsilonij), xv, massv
end

include("helmholtz.jl")
include("solvers.jl")

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN,
        Gres_J_mol=NaN,
        mass_density_kg_m3=NaN,
        lnphi=fill(NaN, n),
        P_Pa=NaN,
        eta=NaN,
        converged=false,
        message=message,
    )
end

function _state_result(point, T, P, x, masses, phase, root_count)
    lp = _lnphi(point, x)
    logz = log1p(point.zres)
    a = point.a.v
    at = point.a.d[2]
    h = R * T * (-T * at + point.zres)
    s_rho = R * (-T * at - a)
    s_tp = s_rho + R * logz
    g = R * T * (a + point.zres - logz)
    mass_density = point.rho * sum(x .* masses) * 1.0e-3
    all(isfinite, lp) &&
        all(isfinite, (h, s_rho, s_tp, g, mass_density)) ||
        return _state_failure(length(x), "Nonfinite thermodynamic property")
    return (
        rho_mol_m3=point.rho,
        Z=point.Z,
        Ares_J_mol=R * T * a,
        Hres_J_mol=h,
        Sres_J_mol_K=s_rho,
        Sres_TP_J_mol_K=s_tp,
        Gres_J_mol=g,
        mass_density_kg_m3=mass_density,
        lnphi=lp,
        P_Pa=point.P,
        eta=point.eta,
        pressure_residual_Pa=point.P - P,
        dP_drho_Pa_m3_mol=point.dpdrho,
        phase=phase,
        mechanically_stable=true,
        admissible_root_count=root_count,
        converged=true,
        message="Converged",
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Density may be zero.
`converged` describes successful evaluation, not thermodynamic stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive_number(T_K, "T_K")
    rho = _positive_number(rho_mol_m3, "rho_mol_m3"; allow_zero=true)
    model, xv, _ = _inputs(x, m, sigma_A, epsilon_K, kij)
    c3 = _c3(T, xv, model)
    eta = rho * NUMBER_FACTOR * c3
    isfinite(eta) && eta < ETA_CLOSE ||
        throw(DomainError(eta, "packing fraction must be below pi/(3sqrt(2))"))
    try
        point = _point(T, eta, xv, model, c3)
        if !_finite_point(point)
            return (
                P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
                converged=false, message="Nonfinite EOS evaluation",
            )
        end
        return (
            P_Pa=point.P,
            Z=point.Z,
            Ares_J_mol=R * T * point.a.v,
            rho_mol_m3=point.rho,
            eta=point.eta,
            dP_drho_Pa_m3_mol=point.dpdrho,
            mechanically_stable=point.dpdrho > 0.0,
            converged=true,
            message="Evaluated",
        )
    catch err
        if err isa DomainError || err isa OverflowError
            return (
                P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
                converged=false, message=sprint(showerror, err),
            )
        end
        rethrow()
    end
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a mechanically stable homogeneous density root. `phase` is "vapor",
"liquid", or "stable". The stable option compares homogeneous-root Gibbs
energies at the supplied composition; it does not perform a mixture flash.

Sres_J_mol_K uses the fixed-temperature, fixed-density ideal-gas reference
represented by the supplied public table. Sres_TP_J_mol_K additionally
includes R*log(Z), as in Appendix A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive_number(T_K, "T_K")
    P = _positive_number(P_Pa, "P_Pa")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    model, xv, masses = _inputs(
        x, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol)
    try
        profile = _make_profile(T, xv, model)
        points = _density_points(profile, P)
        isempty(points) &&
            return _state_failure(length(xv), "No converged mechanically stable density root")
        index = if phase_name == "vapor"
            1
        elseif phase_name == "liquid"
            length(points)
        else
            energies = [
                point.a.v + point.zres - log1p(point.zres)
                for point in points
            ]
            argmin(energies)
        end
        return _state_result(
            points[index], T, P, xv, masses, phase_name, length(points))
    catch err
        if err isa DomainError || err isa OverflowError
            return _state_failure(length(xv), sprint(showerror, err))
        end
        rethrow()
    end
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal binary vapor-liquid coexistence for a specified liquid
composition. Pure endpoints, and a length-one pure-fluid input, are supported.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive_number(T_K, "T_K")
    model, xv, _ = _inputs(
        x_liquid, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol)
    try
        profile = _make_profile(T, xv, model)
        return _solve_bubble(profile)
    catch err
        if err isa DomainError || err isa OverflowError
            return _bubble_failure(length(xv), sprint(showerror, err))
        end
        rethrow()
    end
end

end