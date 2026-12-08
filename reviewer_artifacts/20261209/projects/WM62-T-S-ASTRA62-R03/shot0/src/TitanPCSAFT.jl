module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop, interaction_parameters
export P_pcsaft_rho, P_pcsaft_eta, Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, alphaV
export cp_solid, cp0_idealgas_joback, cpcv_ssound, intext_linear
export univ_cst, binary_N2CH4_demo, pcsaft_demo, resol_sys2x2
export binary_diagram, write_binary_diagram, alkane_parameters

const R = 8.31446261815324
const NA = 6.0221413e23
const KB_TITAN = 1.3806488e-23
const R_TITAN = 8.3144621
const RP_TITAN = KB_TITAN * NA
const ANGSTROM3 = 1.0e-30
const BAR = 1.0e5
const MAXETA = pi / (3 * sqrt(2.0))
const CSSTEP = 1.0e-20

include("parameters.jl")
include("eos.jl")
include("solvers.jl")
include("native.jl")
include("heat.jl")
include("equilibrium.jl")

end