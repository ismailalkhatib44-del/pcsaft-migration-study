module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop, interaction_parameters
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho, alphaV
export cp_solid, cp0_idealgas_joback, cpcv_ssound
export univ_cst, intext_linear, resol_sys2x2
export binary_N2CH4_demo, binary_equilibrium, write_diagram, pcsaft_demo
export alkane_parameters, numerical_precision

const R = 8.31446261815324
const NA = 6.02214076e23
const ANG3 = 1.0e-30
const BAR = 1.0e5
const MAXETA = pi / (3.0 * sqrt(2.0))
const SOURCE_NA = 6.0221413e23
const SOURCE_KB = 1.3806488e-23
const SOURCE_R = 8.3144621
const SI = (na=NA, rp=R, re=R)
const TITAN = (na=SOURCE_NA, rp=SOURCE_KB * SOURCE_NA, re=SOURCE_R)

include("eos.jl")
include("roots.jl")
include("equilibrium.jl")
include("database.jl")
include("native.jl")
include("heat.jl")
include("examples.jl")

end