module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop, interaction_parameters
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho, alphaV
export cp_solid, cp0_idealgas_joback, cpcv_ssound
export intext_linear, univ_cst, resol_sys2x2
export binary_N2CH4_demo, pcsaft_demo, write_binary_diagram
export display_compil_numpres, concapath
export R, Navo, kB, R_gas, onebar_in_Pa, angstrom_meter, onekgm3_in_gcm3

const R = 8.31446261815324
const Navo = 6.0221413e23
const kB = 1.3806488e-23
const R_gas = 8.3144621
const onebar_in_Pa = 1.0e5
const angstrom_meter = 1.0e-10
const onekgm3_in_gcm3 = 1.0e-3

# The explicit-parameter API uses the contract gas constant and SI Avogadro
# constant. The source-compatible API preserves Cordier's numerical constants.
const SI = (R=R, Rp=R, NA=6.02214076e23)
const TITAN = (R=R_gas, Rp=kB*Navo, NA=Navo)
const ETA_MAX = pi / (3 * sqrt(2.0))
const CS_STEP = 1.0e-20

include("model.jl")
include("roots.jl")
include("equilibrium.jl")
include("database.jl")
include("native.jl")
include("caloric.jl")
include("examples.jl")

end