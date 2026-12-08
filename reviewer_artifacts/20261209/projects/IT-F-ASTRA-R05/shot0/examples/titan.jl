using TitanPCSAFT

# Explicit frozen Titan parameters, ordered N2, CH4.
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid", "stable")
    state = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, phase)
    println(phase, ": ", state)
end

bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
println("110 K bubble point: ", bubble)

if bubble.converged
    liquid = evaluate_pressure(110.0, bubble.rho_liquid_mol_m3,
                               x, m, sigma, epsilon, kij)
    vapor = evaluate_pressure(110.0, bubble.rho_vapor_mol_m3,
                              bubble.y_vapor, m, sigma, epsilon, kij)
    println("Pressure closure (Pa): ", liquid.P_Pa - vapor.P_Pa)
end