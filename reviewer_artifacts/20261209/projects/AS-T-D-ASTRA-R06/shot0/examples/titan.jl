using TitanPCSAFT

m = [1.2414, 1.0000]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.20, 0.80]

for phase in ("vapor", "liquid")
    state = evaluate_state(
        90.0, 1.5e5, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)
    if state.converged
        println(phase, ": rho = ", state.rho_mol_m3,
                " mol/m3; mass density = ", state.rho_mass_kg_m3,
                " kg/m3; Z = ", state.Z)
    else
        println(phase, ": ", state.message)
    end
end

bubble = bubble_point(
    110.0, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
if bubble.converged
    println("Bubble pressure = ", bubble.P_Pa / 1.0e5, " bar")
    println("Vapor composition = ", bubble.y_vapor)
else
    println("Bubble calculation: ", bubble.message)
end