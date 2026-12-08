using TitanPCSAFT

m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid")
    s = evaluate_state(90.0, 150000.0, x, m, sigma_A,
                       epsilon_K, mass_g_mol, kij, phase)
    println((phase = phase, rho_mass_kg_m3 = s.rho_mass_kg_m3,
             Z = s.Z, lnphi = s.lnphi))
end

b = bubble_point(110.0, x, m, sigma_A, epsilon_K, mass_g_mol, kij)
println(b)

p = evaluate_pressure(110.0, b.rho_liquid_mol_m3, x,
                      m, sigma_A, epsilon_K, kij)
println((bubble_pressure = b.P_Pa, liquid_pressure_check = p.P_Pa))