module TitanPCSAFT

using Printf

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho, alphaV
export cp_solid, cp0_idealgas_joback, cpcv_ssound
export univ_cst, intext_linear, resol_sys2x2
export binary_equilibrium, binary_diagram, write_binary_diagram, pcsaft_demo
export gross_parameters, alkane_parameters

const R = 8.31446261815324
const Navo = 6.0221413e23
const kB = R / Navo
const angstrom_meter = 1.0e-10
const onebar_in_Pa = 1.0e5
const onekgm3_in_gcm3 = 1.0e-3
const MAX_ETA = pi / (3sqrt(2.0)) - 1.0e-7

include("core.jl")
include("equilibrium.jl")
include("source_api.jl")
include("correlations.jl")

end