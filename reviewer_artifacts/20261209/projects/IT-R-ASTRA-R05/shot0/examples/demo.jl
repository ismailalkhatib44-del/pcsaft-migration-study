using TitanPCSAFT

# Explicit parameters from the supplied Titan database slice.
m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid")
    state = evaluate_state(90.0, 1.5e5, x, m, sigma_A, epsilon_K,
                           molar_mass_g_mol, kij, phase)
    println(phase, ": rho = ", state.rho_kg_m3, " kg/m3; Z = ", state.Z)
    println("ln(phi) = ", state.lnphi)
end

bubble = bubble_point(110.0, x, m, sigma_A, epsilon_K,
                     molar_mass_g_mol, kij)
if bubble.converged
    println("110 K bubble pressure = ", bubble.P_Pa, " Pa")
    println("vapor composition = ", bubble.y_vapor)
else
    println("Bubble calculation: ", bubble.message)
end

pure = evaluate_state(298.15, 1.0e6, [1.0], [1.0], [3.7039], [150.030],
                      [16.0425], zeros(1, 1), "stable")
println("Pure methane example: ", pure)