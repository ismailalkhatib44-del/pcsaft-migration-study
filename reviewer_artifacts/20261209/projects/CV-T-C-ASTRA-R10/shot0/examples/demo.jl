using TitanPCSAFT

# Explicit Titan parameters from the supplied Cordier/Tan material.
m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.2230, 150.0300]
mass = [28.0134, 16.0425]
kij = [0.0 0.030; 0.030 0.0]
x = [0.20, 0.80]

for phase in ("vapor", "liquid", "stable")
    state = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, phase)
    println(phase, ": ", state)
end

bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
println("Bubble point at 110 K: ", bubble)

if bubble.converged
    liquid = evaluate_state(
        110.0, bubble.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid",
    )
    vapor = evaluate_state(
        110.0, bubble.P_Pa, bubble.y_vapor,
        m, sigma, epsilon, mass, kij, "vapor",
    )
    if liquid.converged && vapor.converged
        residual = log.(x) .+ liquid.lnphi .-
                   log.(bubble.y_vapor) .- vapor.lnphi
        println("Component log-fugacity residuals: ", residual)
    end
end