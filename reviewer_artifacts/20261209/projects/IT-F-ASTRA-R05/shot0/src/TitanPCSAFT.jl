module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = pi / (3 * sqrt(2.0)) - 1.0e-10

include("thermodynamics.jl")
include("equilibria.jl")

end