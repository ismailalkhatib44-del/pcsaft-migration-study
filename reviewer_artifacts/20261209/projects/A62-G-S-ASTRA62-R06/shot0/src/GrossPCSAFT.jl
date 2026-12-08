module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const PACKING_FACTOR = (pi / 6.0) * NA * ANGSTROM3
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const CS_STEP = 1.0e-20

include("parameters.jl")
include("helmholtz.jl")
include("density.jl")
include("properties.jl")
include("equilibrium.jl")

end