module ChainSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_FACTOR = NA * 1.0e-30
const MAX_ETA = pi / (3.0 * sqrt(2.0))
const CS_STEP = 1.0e-20

include("inputs.jl")
include("helmholtz.jl")
include("density.jl")
include("properties.jl")
include("bubble.jl")

end