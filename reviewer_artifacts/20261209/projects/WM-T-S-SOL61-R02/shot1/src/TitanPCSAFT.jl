module TitanPCSAFT

using Printf

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho
export alphaV, cpcv_ssound, cp_solid, cp0_idealgas_joback
export univ_cst, intext_linear, resol_sys2x2
export binary_N2CH4_demo, pcsaft_demo, paper_parameters, alkane_parameters
export source_enthalpy, association_terms, utility

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = pi / (3sqrt(2.0)) - 1.0e-9
const DATA_DIR = normpath(joinpath(@__DIR__, "..", "data"))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
end

function positive(v, label)
    w = Float64(v)
    isfinite(w) && w > 0 || throw(ArgumentError("$label must be finite and positive"))
    return w
end

function parameters(m, sigma, epsilon, mass)
    n = length(m)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(sigma) == length(epsilon) == length(mass) == n ||
        throw(ArgumentError("component parameter dimensions differ"))
    mv = [positive(t, "m") for t in m]
    sv = [positive(t, "sigma_A") for t in sigma]
    ev = [positive(t, "epsilon_K") for t in epsilon]
    wv = [positive(t, "molar_mass_g_mol") for t in mass]
    return Parameters(mv, sv, ev, wv)
end

function composition(x, n)
    length(x) == n || throw(ArgumentError("composition dimension differs from parameters"))
    v = Float64.(collect(x))
    all(isfinite, v) && all(t -> t >= 0, v) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    abs(sum(v) - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return v ./ sum(v)
end

function interactions(kij, n)
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    k = Matrix{Float64}(kij)
    all(isfinite, k) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(k - transpose(k))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(k[i, i]) <= 1e-12, 1:n) ||
        throw(ArgumentError("kij must have a zero diagonal"))
    return (k + transpose(k)) ./ 2
end

function checkphase(phase; stable=true)
    s = String(phase)
    allowed = stable ? ("stable", "vapor", "liquid") : ("vapor", "liquid")
    s in allowed || throw(ArgumentError("phase must be one of $(allowed)"))
    return s
end

include("core.jl")
include("solvers.jl")
include("correlations.jl")
include("named.jl")
include("utilities.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Nonassociating PC-SAFT at prescribed molar density. Negative calculated
pressure is returned as an EOS result; no fugacity logarithm is evaluated.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K, "T_K")
    rho = positive(rho_mol_m3, "rho_mol_m3")
    p = parameters(m, sigma_A, epsilon_K, ones(length(m)))
    xv = composition(x, length(m))
    k = interactions(kij, length(m))
    return pressure_result(T, rho, xv, p, k)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the smallest/largest mechanically stable density root for vapor/liquid,
or the lowest homogeneous Gibbs energy for stable. This is not a mixture flash.

Sres_J_mol_K is relative to the ideal gas at the same T and molar density,
matching the supplied public entropy values. Sres_PT_J_mol_K is relative
to the ideal gas at the same T and P, as in Gross and Sadowski A.47--A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive(T_K, "T_K")
    P = positive(P_Pa, "P_Pa")
    p = parameters(m, sigma_A, epsilon_K, molar_mass_g_mol)
    xv = composition(x, length(m))
    k = interactions(kij, length(m))
    ph = checkphase(phase)
    return state_at(T, P, xv, p, t -> k, ph)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point with distinct liquid and vapor roots.
Endpoint compositions use pure-component saturation. Failures return
converged=false; no single-phase equality is accepted as a bubble point.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive(T_K, "T_K")
    length(m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    p = parameters(m, sigma_A, epsilon_K, molar_mass_g_mol)
    xv = composition(x_liquid, 2)
    k = interactions(kij, 2)
    return bubble_solve(T, xv, p, t -> k)
end

end