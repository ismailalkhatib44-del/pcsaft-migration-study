using TitanPCSAFT

# Explicit Titan parameters from the supplied database.
m = [1.2414, 1.0000]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.2230, 150.0300]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.20, 0.80]

for phase in ("vapor", "liquid", "stable")
    result = evaluate_state(90.0, 150000.0, x, m, sigma_A, epsilon_K,
                            molar_mass_g_mol, kij, phase)
    println(phase, ": ", result)
    if result.converged
        check = evaluate_pressure(90.0, result.rho_mol_m3, x,
                                  m, sigma_A, epsilon_K, kij)
        println("Reconstructed pressure / Pa: ", check.P_Pa)
    end
end

bubble = bubble_point(110.0, x, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
println("Bubble point: ", bubble)