using PCSAFT

# Explicit methane/propane parameters, ordered identically in every vector.
m = [1.0, 2.0020]
sigma_A = [3.7039, 3.6184]
epsilon_K = [150.03, 208.11]
mass_g_mol = [16.0425, 44.0956]
kij = zeros(2, 2)

state = evaluate_state(423.15, 2.0e6, [0.5, 0.5],
                       m, sigma_A, epsilon_K, mass_g_mol, kij, "stable")
println(state)

if state.converged
    pressure = evaluate_pressure(423.15, state.rho_mol_m3, [0.5, 0.5],
                                 m, sigma_A, epsilon_K, kij)
    println(pressure)
end

bubble = bubble_point(200.0, [0.35, 0.65],
                      m, sigma_A, epsilon_K, mass_g_mol, kij)
println(bubble)