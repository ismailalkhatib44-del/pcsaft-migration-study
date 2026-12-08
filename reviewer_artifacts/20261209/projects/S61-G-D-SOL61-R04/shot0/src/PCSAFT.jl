module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const KBOLTZMANN = R / AVOGADRO
const NUMBER_PER_MOLAR = AVOGADRO * 1.0e-30
const PACKING_LIMIT = Float64(pi) / (3.0 * sqrt(2.0))
const ETA_MAX = PACKING_LIMIT * (1.0 - 1.0e-9)

include("jets.jl")
include("eos.jl")
include("density.jl")
include("bubble.jl")

end