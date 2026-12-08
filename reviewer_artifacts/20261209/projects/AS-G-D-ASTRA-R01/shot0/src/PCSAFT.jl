module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

include("dual.jl")
include("kernel.jl")
include("density.jl")
include("properties.jl")
include("equilibrium.jl")

end