using TitanPCSAFT

m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid")
    state = evaluate_state(90.0, 150000.0, x, m, sigma_A, epsilon_K,
                           molar_mass_g_mol, kij, phase)
    println((phase=phase, rho_mol_m3=state.rho_mol_m3,
             rho_mass_kg_m3=state.rho_mass_kg_m3,
             Z=state.Z, phi=state.phi))
end

bubble = bubble_point(110.0, x, m, sigma_A, epsilon_K,
                     molar_mass_g_mol, kij)
if bubble.converged
    println((P_bar=bubble.P_Pa / 1.0e5, y_vapor=bubble.y_vapor,
             rho_liquid_mol_m3=bubble.rho_liquid_mol_m3,
             rho_vapor_mol_m3=bubble.rho_vapor_mol_m3))
else
    println(bubble.message)
end