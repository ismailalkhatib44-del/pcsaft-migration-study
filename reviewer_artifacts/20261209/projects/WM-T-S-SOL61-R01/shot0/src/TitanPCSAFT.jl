module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, alphaV
export cp_solid, cp0_idealgas_joback, cpcv_ssound, univ_cst
export intext_linear, resol_sys2x2, binary_N2CH4_demo, pcsaft_demo
export alkane_parameters

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const SOURCE_R = 8.3144621
const SOURCE_NA = 6.0221413e23
const SOURCE_KB = 1.3806488e-23
const ANGSTROM_M = 1e-10
const ETA_MAX = 0.74048

include("eos.jl")
include("solvers.jl")
include("correlations.jl")
include("native.jl")

end