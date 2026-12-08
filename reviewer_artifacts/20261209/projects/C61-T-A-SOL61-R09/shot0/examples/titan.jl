using TitanPCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "liquid")
vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "vapor")
println("Liquid mass density (kg/m3): ", liquid.rho_kg_m3)
println("Vapor mass density (kg/m3): ", vapor.rho_kg_m3)

bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
println("Bubble pressure (Pa): ", bubble.P_Pa)
println("Vapor composition: ", bubble.y_vapor)
println("Converged: ", bubble.converged)