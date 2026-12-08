using TitanPCSAFT

# Explicit parameters from the supplied N2/CH4 fixture.
m = [1.2414, 1.0000]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid")
    s = evaluate_state(90.0, 1.5e5, x, m, sigma_A, epsilon_K,
                       mass_g_mol, kij, phase)
    println(phase, ": rho = ", s.rho_mol_m3, " mol/m3; ",
            s.rho_kg_m3, " kg/m3; Z = ", s.Z)
    println("ln(phi) = ", s.lnphi)
end

s = evaluate_state(298.15, 8e6, [0.5, 0.5], m, sigma_A, epsilon_K,
                   mass_g_mol, kij, "stable")
println("Room-temperature state: ", s)

check = evaluate_pressure(298.15, s.rho_mol_m3, [0.5, 0.5],
                          m, sigma_A, epsilon_K, kij)
println("Pressure recovered from density: ", check.P_Pa, " Pa")

b = bubble_point(110.0, x, m, sigma_A, epsilon_K, mass_g_mol, kij)
println("Bubble point: ", b)