module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_MOL = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_SEARCH_MAX = ETA_MAX * (1.0 - 1.0e-10)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return v
end

function _vector(values, name, n)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    length(values) == n ||
        throw(DimensionMismatch("$name must contain $n entries"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(collect(values))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _inputs(T, x, m, sigma, epsilon, kij; mass=nothing)
    temperature = _positive(T, "T_K")
    m isa AbstractVector || throw(ArgumentError("m must be a vector"))
    n = length(m)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))

    mm = _vector(m, "m", n)
    ss = _vector(sigma, "sigma_A", n)
    ee = _vector(epsilon, "epsilon_K", n)
    xx = _vector(x, "x", n)

    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be strictly positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be strictly positive"))
    all(v -> v > 0.0, ee) ||
        throw(ArgumentError("energy parameters must be strictly positive"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    isfinite(total) && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    xx ./= total

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = value
            kk[j, i] = value
        end
    end

    masses = Float64[]
    if mass !== nothing
        masses = _vector(mass, "molar_mass_g_mol", n)
        all(v -> v > 0.0, masses) ||
            throw(ArgumentError("molar masses must be strictly positive"))
    end

    return temperature, xx, Model(mm, ss, ee, kk), masses
end

include("helmholtz.jl")
include("equilibrium.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT equation at fixed molar
density. Density is in mol/m³, temperature in K, and sigma in angstrom.
Zero density returns the exact ideal-gas limit. Negative calculated pressure
and mechanical instability are permissible EOS evaluations and are reported.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, model, _ = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))

    w = _prepare(T, xx, model)
    eta = rho * ANGSTROM3_PER_MOL * w.q[4]
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must lie in [0, pi/(3sqrt(2)))"))

    c = _at_eta(T, eta, w)
    good = all(isfinite, (c.P, c.Z, c.a, c.dp_deta))
    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=R * T * c.a,
        converged=good,
        eta=eta,
        dP_drho_mol_m3=c.dp_deta * w.q[4] * ANGSTROM3_PER_MOL,
        mechanically_stable=c.dp_deta > 0.0,
        message=good ? "Fixed-density EOS evaluation completed." :
                     "Nonfinite EOS evaluation."
    )
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN,
        Gres_J_mol=NaN,
        lnphi=fill(NaN, n),
        converged=false,
        message=message
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a mechanically stable homogeneous density root. `phase` is "vapor",
"liquid", or "stable". The first two select the lowest/highest density
root; "stable" minimizes molar Gibbs energy among the homogeneous roots.

`Sres_J_mol_K` is the residual entropy at equal T and density, matching the
supplied public reference table. `Sres_TP_J_mol_K` is the residual entropy
at equal T and pressure, as in Gross and Sadowski Eq. A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, model, masses = _inputs(
        T_K, x, m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol)
    P = _positive(P_Pa, "P_Pa")
    phase isa Union{AbstractString, Symbol} ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    which = lowercase(String(phase))
    which in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    w = _prepare(T, xx, model)
    edges = _spinodal_edges(T, w)
    roots = _density_roots(T, P, w, edges)
    isempty(roots) && return _state_failure(
        length(xx), "No converged mechanically stable density root was found.")

    index = if which == "vapor"
        1
    elseif which == "liquid"
        length(roots)
    else
        energies = [_gibbs_reduced(_at_eta(T, eta, w)) for eta in roots]
        argmin(energies)
    end

    eta = roots[index]
    c = _chemical(T, eta, w, model)
    if !(isfinite(c.Z) && c.Z > 0.0 && all(isfinite, c.mu))
        return _state_failure(length(xx), "Invalid fugacity at the selected root.")
    end

    # Differentiate at fixed molecular number density, not fixed eta.
    wt = _prepare(_Jet(T, 1.0, 0.0), xx, model)
    at = _helmholtz(c.rho_A * wt.q[4], wt)
    lnZ = log(c.Z)
    lnphi = c.mu .- lnZ
    ares = R * T * c.a
    ures = -R * T^2 * at.d1
    hres = ures + R * T * (c.Z - 1.0)
    sres_tv = -R * (c.a + T * at.d1)
    sres_tp = sres_tv + R * lnZ
    gres = R * T * (c.a + c.Z - 1.0 - lnZ)

    good = all(isfinite, (ares, hres, sres_tv, sres_tp, gres)) &&
           all(isfinite, lnphi)
    return (
        rho_mol_m3=c.rho,
        rho_mass_kg_m3=c.rho * sum(xx .* masses) / 1000.0,
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=ares,
        Ures_J_mol=ures,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres_tv,
        Sres_TV_J_mol_K=sres_tv,
        Sres_TP_J_mol_K=sres_tp,
        Gres_J_mol=gres,
        lnphi=lnphi,
        converged=good,
        eta=eta,
        root_count=length(roots),
        mechanically_stable=c.dp_deta > 0.0,
        pressure_residual_Pa=c.P - P,
        message=good ? "Homogeneous density root converged." :
                     "Nonfinite thermodynamic property."
    )
end

end