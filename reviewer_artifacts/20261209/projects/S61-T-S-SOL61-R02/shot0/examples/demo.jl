using TitanPCSAFT

m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.2230, 150.0300]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid", "stable")
    result = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon,
                            mass, kij, phase)
    println((phase=phase, converged=result.converged,
             rho_mol_m3=result.rho_mol_m3,
             rho_mass_kg_m3=result.rho_mass_kg_m3,
             Z=result.Z, lnphi=result.lnphi))
end

bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
println(bubble)