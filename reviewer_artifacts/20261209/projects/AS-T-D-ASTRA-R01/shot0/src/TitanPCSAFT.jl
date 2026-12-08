module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0))
const ETA_UPPER = ETA_LIMIT * (1.0 - 1.0e-10)
const FUGACITY_TOL = 2.0e-8

include("core.jl")
include("density.jl")
include("equilibrium.jl")

end