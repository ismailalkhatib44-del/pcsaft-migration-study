module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = Float64(pi) / (3.0 * sqrt(2.0))

include("differentiation.jl")
include("thermodynamics.jl")
include("solvers.jl")

end