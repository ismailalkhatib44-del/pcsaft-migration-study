using GrossPCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 2.0e6, [0.5, 0.5], m, sigma, epsilon, mass, kij, "stable",
)
println(state)
state.converged || error(state.message)
println("Fugacity coefficients: ", exp.(state.lnphi))

pressure = evaluate_pressure(
    298.15, state.rho_mol_m3, [0.5, 0.5], m, sigma, epsilon, kij,
)
println("Pressure recovered from density: ", pressure.P_Pa, " Pa")

bubble = bubble_point(
    110.0, [0.5, 0.5], m, sigma, epsilon, mass, kij,
)
println(bubble)
bubble.converged || error(bubble.message)