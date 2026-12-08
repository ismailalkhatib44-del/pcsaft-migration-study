module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, ConvergenceError

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const NUMBER_DENSITY_FACTOR = AVOGADRO * ANGSTROM3
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX - 1.0e-10

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

include("model.jl")
include("equilibrium.jl")

end