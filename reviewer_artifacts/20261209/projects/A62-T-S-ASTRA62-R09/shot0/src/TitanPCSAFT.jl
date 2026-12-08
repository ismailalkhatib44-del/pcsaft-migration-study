module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const MOL_TO_NUMBER = AVOGADRO * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const CS_STEP = 1.0e-20

include("model.jl")
include("density.jl")
include("properties.jl")
include("equilibrium.jl")

end