module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho
export read_database_pcsaft, extract_species_prop, interaction_parameters
export alphaV, cp_solid, cp0_idealgas_joback, cpcv_ssound
export univ_cst, intext_linear, resol_sys2x2
export pcsaft_demo, binary_N2CH4_demo, binary_diagram, write_diagram
export residual_properties, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const SOURCE_NA = 6.0221413e23
const SOURCE_KB = 1.3806488e-23
const SOURCE_R = 8.3144621
const ANGSTROM3 = 1.0e-30
const BAR = 1.0e5
const ETA_MAX = Float64(pi) / (3.0 * sqrt(2.0))
const CS_STEP = 1.0e-20

include("model.jl")
include("roots.jl")
include("equilibrium.jl")
include("database.jl")
include("native.jl")
include("heat.jl")
include("examples.jl")

end