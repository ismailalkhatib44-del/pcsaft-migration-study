using TitanPCSAFT

# Explicit frozen Titan parameters. No database or network access is needed.
m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
masses = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid", "stable")
    state = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, phase)
    println(phase, ": ", state)
end

bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
println("Bubble point at 110 K: ", bubble)
println("Liquid pressure check: ",
        evaluate_pressure(110.0, bubble.rho_liquid_mol_m3,
                          x, m, sigma, epsilon, kij))