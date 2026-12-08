module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_AV = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_AV * 1.0e-30
const PACKING_FACTOR = (pi / 6.0) * NUMBER_DENSITY_FACTOR
const MAX_ETA = pi / (3.0 * sqrt(2.0))

include("derivatives.jl")
include("model.jl")
include("density.jl")
include("properties.jl")
include("bubble.jl")

end