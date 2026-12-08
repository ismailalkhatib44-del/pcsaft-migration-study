using TitanPCSAFT

m = [1.2414, 1.0000]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.2230, 150.0300]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid", "stable")
    result = evaluate_state(90.0, 1.5e5, x, m, sigma_A, epsilon_K,
                            molar_mass_g_mol, kij, phase)
    println(phase, ": ", result)
end

state = evaluate_state(298.15, 2.0e6, x, m, sigma_A, epsilon_K,
                       molar_mass_g_mol, kij, "stable")
pressure = evaluate_pressure(298.15, state.rho_mol_m3, x, m,
                             sigma_A, epsilon_K, kij)
println("Pressure round trip: ", pressure)

bubble = bubble_point(110.0, x, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
println("Bubble point: ", bubble)