module TitanPCSAFT

using Printf

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop, interaction_parameters
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho, univ_cst
export alphaV, cpcv_ssound, cp_solid, cp0_idealgas_joback
export intext_linear, resol_sys2x2, binary_N2CH4_demo, binary_diagram
export pcsaft_demo, titan_database, write_diagram, numerical_precision

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM = 1.0e-10
const BAR = 1.0e5
const ETA_MAX = pi / (3 * sqrt(2.0))

# The original implementation used independent rounded values for R, kB and NA.
const SOURCE_NA = 6.0221413e23
const SOURCE_KB = 1.3806488e-23
const SOURCE_R = 8.3144621
const SI = (NA=NA, Rp=R, Ra=R)
const TITAN = (NA=SOURCE_NA, Rp=SOURCE_KB*SOURCE_NA, Ra=SOURCE_R)

include("eos.jl")
include("roots.jl")
include("bubble.jl")
include("database.jl")
include("correlations.jl")
include("native.jl")
include("examples.jl")

end