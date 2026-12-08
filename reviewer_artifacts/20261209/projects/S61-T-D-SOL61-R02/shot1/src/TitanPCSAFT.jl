module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = R / AVOGADRO
const ANGSTROM_M = 1.0e-10
const NUMBER_DENSITY_SCALE = AVOGADRO * 1.0e-30
const PI = Float64(pi)
const ETA_MAX = PI / (3.0 * sqrt(2.0))

include("dual.jl")
include("eos.jl")
include("solvers.jl")

end