using TitanPCSAFT

# Nitrogen and methane parameters from the supplied Titan database slice.
m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid", "stable")
    state = evaluate_state(90.0, 1.5e5, x, m, sigma_A, epsilon_K,
                           molar_mass_g_mol, kij, phase)
    println(phase, ": ", state)
end

bubble = bubble_point(110.0, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
println("Bubble point: ", bubble)