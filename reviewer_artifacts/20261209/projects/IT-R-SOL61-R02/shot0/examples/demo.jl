using TitanPCSAFT

m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid", "stable")
    state = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                           mass, kij, phase)
    println((phase=phase, rho_mol_m3=state.rho_mol_m3,
             rho_kg_m3=state.rho_kg_m3, Z=state.Z, lnphi=state.lnphi))
end

bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
println(bubble)