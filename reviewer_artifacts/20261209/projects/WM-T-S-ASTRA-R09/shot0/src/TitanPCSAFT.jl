module TitanPCSAFT

using LinearAlgebra
using Printf

export evaluate_state, evaluate_pressure, bubble_point
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho
export read_database_pcsaft, extract_species_prop, interaction_parameters
export alphaV, cp_solid, cp0_idealgas_joback, cpcv_ssound
export univ_cst, intext_linear, resol_sys2x2
export binary_N2CH4_demo, pcsaft_demo, source_enthalpy
export paper_parameters, alkane_parameters

const R = 8.31446261815324
const N_A = 6.02214076e23
const kB = R / N_A
const ANGSTROM3 = 1.0e-30
const MAXETA = pi / (3 * sqrt(2.0)) - 1.0e-9

include("core.jl")
include("equilibrium.jl")
include("database.jl")
include("correlations.jl")
include("wrappers.jl")

end