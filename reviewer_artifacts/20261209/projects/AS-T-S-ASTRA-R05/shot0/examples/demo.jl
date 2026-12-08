using TitanPCSAFT

# Explicit Titan N2/CH4 parameters from the supplied material.
m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.2230, 150.0300]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(298.15, 2.0e6, [0.5, 0.5],
                       m, sigma, epsilon, mass, kij, "stable")
println(state)

pressure = evaluate_pressure(298.15, state.rho_mol_m3, [0.5, 0.5],
                             m, sigma, epsilon, kij)
println(pressure)

bubble = bubble_point(110.0, [0.2, 0.8], m, sigma, epsilon, mass, kij)
println(bubble)