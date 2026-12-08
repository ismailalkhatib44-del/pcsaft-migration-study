module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, heat_capacity
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho, alphaV, cpcv_ssound
export read_database_pcsaft, extract_species_prop, cp_solid, cp0_idealgas_joback
export univ_cst, intext_linear, resol_sys2x2, legacy_enthalpy
export binary_N2CH4_demo, pcsaft_demo, nalkane_correlation

const R = 8.31446261815324
const Navo = 6.0221413e23
const kB = R / Navo
const angstrom_meter = 1e-10
const onebar_in_Pa = 1e5
const ETAMAX = pi / (3sqrt(2.0))
const DATA_DIR = normpath(joinpath(@__DIR__, "..", "DATABASE_PCSAFT"))

getq(q, key, default) = hasproperty(q, key) ? getproperty(q, key) : default

include("Core.jl")
include("Correlations.jl")
include("Equilibrium.jl")
include("NamedInterfaces.jl")

end