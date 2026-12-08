module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export R, N_A, K_B, ConvergenceError

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const ANGSTROM3 = 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0))
const ETA_UPPER = ETA_LIMIT * (1.0 - 1.0e-10)
const BUBBLE_TOL = 1.0e-8
const PHASE_SEPARATION = 1.0e-5

"""
A numerical calculation failed to establish a converged physical solution.
Invalid user inputs instead produce ArgumentError or DomainError.
"""
struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, err::ConvergenceError) = print(io, err.message)

include("dual.jl")
include("eos.jl")
include("solvers.jl")
include("equilibrium.jl")

end