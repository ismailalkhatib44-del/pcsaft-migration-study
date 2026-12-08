using TitanPCSAFT

# Explicit Titan parameters from the supplied database.
x = [0.2, 0.8]
m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

for phase in ("vapor", "liquid")
    state = evaluate_state(90.0, 150000.0, x, m, sigma_A,
        epsilon_K, mass_g_mol, kij, phase)
    println(phase, ": ", state)
end

bubble = bubble_point(110.0, x, m, sigma_A, epsilon_K, mass_g_mol, kij)
println("Bubble point: ", bubble)