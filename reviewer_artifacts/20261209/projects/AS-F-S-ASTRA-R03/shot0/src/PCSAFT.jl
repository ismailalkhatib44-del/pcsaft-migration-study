module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0))
const ETA_SEARCH_MAX = 0.7404

include("dual.jl")
include("eos.jl")
include("density.jl")
include("bubble.jl")
include("api.jl")

end