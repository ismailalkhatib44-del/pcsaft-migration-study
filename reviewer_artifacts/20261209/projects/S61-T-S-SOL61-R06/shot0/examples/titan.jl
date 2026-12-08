using TitanPCSAFT

x = [0.2, 0.8]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
masses = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

for phase in ("vapor", "liquid", "stable")
    state = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                           masses, kij, phase)
    println((phase=phase, rho_mol_m3=state.rho_mol_m3,
             rho_mass_kg_m3=state.rho_mass_kg_m3,
             Z=state.Z, lnphi=state.lnphi))
end

bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
println(bubble)