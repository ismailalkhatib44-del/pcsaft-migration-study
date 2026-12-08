using PCSAFTTitan

m = [1.2414, 1.0000]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.2230, 150.0300]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.20, 0.80]

for phase in ("vapor", "liquid", "stable")
    state = evaluate_state(110.0, 1e5, x, m, sigma_A, epsilon_K,
                           molar_mass_g_mol, kij, phase)
    println((phase=phase, rho_mol_m3=state.rho_mol_m3,
             rho_kg_m3=state.rho_kg_m3, Z=state.Z,
             lnphi=state.lnphi, Hres_J_mol=state.Hres_J_mol))
end

bubble = bubble_point(110.0, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
println(bubble)
if !bubble.converged
    println("Bubble calculation did not converge: ", bubble.message)
end