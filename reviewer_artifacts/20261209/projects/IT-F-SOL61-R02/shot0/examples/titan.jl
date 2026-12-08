using PCSAFTTitan

# Explicit frozen Titan parameters, in component order N2, CH4.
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

bubble = bubble_point(110.0, x, m, sigma_A, epsilon_K,
                     molar_mass_g_mol, kij)
println("110 K bubble point: ", bubble)

if bubble.converged
    pressure = evaluate_pressure(110.0, bubble.rho_liquid_mol_m3,
                                 x, m, sigma_A, epsilon_K, kij)
    println("Liquid pressure round trip: ", pressure.P_Pa, " Pa")
end