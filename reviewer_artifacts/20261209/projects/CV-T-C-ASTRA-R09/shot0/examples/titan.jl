using TitanPCSAFT

# Supplied Titan parameters, ordered N2, CH4.
m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.03]
mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid", "stable")
    result = evaluate_state(90.0, 1.5e5, x, m, sigma_A, epsilon_K,
                            mass_g_mol, kij, phase)
    println((phase=phase, density_kg_m3=result.rho_mass_kg_m3,
             Z=result.Z, lnphi=result.lnphi))
end

bubble = bubble_point(110.0, x, m, sigma_A, epsilon_K, mass_g_mol, kij)
println(bubble)