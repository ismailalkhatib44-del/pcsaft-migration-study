module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const PACK = (pi / 6.0) * NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

include("derivatives.jl")
include("model.jl")
include("density.jl")
include("properties.jl")
include("bubble.jl")

end