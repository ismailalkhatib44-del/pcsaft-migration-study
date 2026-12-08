using TitanPCSAFT

m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.2230, 150.0300]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid", "stable")
    s = evaluate_state(90.0, 1.5e5, x, m, sigma_A, epsilon_K,
                       molar_mass_g_mol, kij, phase)
    println(phase, ": density = ", s.rho_mol_m3, " mol/m3; ",
            s.rho_mass_kg_m3, " kg/m3; Z = ", s.Z)
end

b = bubble_point(110.0, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
println("110 K bubble pressure: ", b.P_Pa / 1.0e5, " bar")
println("Vapor mole fractions: ", b.y_vapor)
println("Coexisting molar densities: ",
        b.rho_liquid_mol_m3, ", ", b.rho_vapor_mol_m3, " mol/m3")