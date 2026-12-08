using TitanPCSAFT

# Explicit Titan parameters from the supplied database slice.
m = [1.2414, 1.0000]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.2230, 150.0300]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.20, 0.80]

for phase in ("vapor", "liquid")
    state = evaluate_state(
        90.0, 1.5e5, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase,
    )
    println(phase, ": ", state)
    println("Pressure reconstructed from density: ",
            evaluate_pressure(90.0, state.rho_mol_m3, x, m, sigma_A, epsilon_K, kij))
end

bubble = bubble_point(
    110.0, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij,
)
println("Binary bubble point: ", bubble)