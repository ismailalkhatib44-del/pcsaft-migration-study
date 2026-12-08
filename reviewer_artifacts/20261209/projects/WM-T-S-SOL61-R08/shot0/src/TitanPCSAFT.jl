module TitanPCSAFT

using Printf

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho, alphaV
export cp_solid, cp0_idealgas_joback, cpcv_ssound, cpcv_ssound_corrected
export univ_cst, intext_linear, resol_sys2x2
export binary_N2CH4_demo, write_binary_diagram, pcsaft_demo
export alkane_parameters

const R = 8.31446261815324
const SOURCE_R = 8.3144621
const SOURCE_KB = 1.3806488e-23
const NAV = 6.0221413e23
const ANGSTROM_M = 1.0e-10
const NUMBER_PER_MOLAR = NAV * ANGSTROM_M^3
const SOURCE_RP = SOURCE_KB * NAV
const ETA_MAX = pi / (3 * sqrt(2.0))

# Rows correspond to polynomial powers 0:6; columns to coefficients 0:2.
const AC = [
    0.9105631445 -0.3084016918 -0.0906148351;
    0.6361281449  0.1860531159  0.4527842806;
    2.6861347891 -2.5030047259  0.5962700728;
   -26.547362491 21.419793629 -1.7241829131;
    97.759208784 -65.255885330 -4.1302112531;
   -159.59154087 83.318680481 13.776631870;
    91.297774084 -33.746922930 -8.6728470368
]
const BC = [
    0.7240946941 -0.5755498075  0.0976883116;
    2.2382791861  0.6995095521 -0.2557574982;
   -4.0025849485  3.8925673390 -9.1558561530;
   -21.003576815 -17.215471648 20.642075974;
    26.855641363 192.67226447 -38.804430052;
    206.55133841 -161.82646165 93.626774077;
   -355.60235612 -165.20769346 -29.666905585
]

include("dual.jl")
include("eos.jl")
include("equilibrium.jl")
include("correlations.jl")
include("native.jl")

end