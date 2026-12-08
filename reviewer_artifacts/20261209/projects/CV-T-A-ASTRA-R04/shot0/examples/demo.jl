using TitanPCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(298.15, 2.0e6, [0.5, 0.5],
                       m, sigma, epsilon, mass, kij, "stable")
println("Molar density: ", state.rho_mol_m3, " mol/m³")
println("Z: ", state.Z)
println("Fugacity coefficients: ", state.phi)
println("Residual enthalpy: ", state.Hres_J_mol, " J/mol")

check = evaluate_pressure(298.15, state.rho_mol_m3, [0.5, 0.5],
                          m, sigma, epsilon, kij)
println("Reconstructed pressure: ", check.P_Pa, " Pa")

bubble = bubble_point(110.0, [0.2, 0.8],
                      m, sigma, epsilon, mass, kij)
println("Bubble pressure: ", bubble.P_Pa, " Pa")
println("Vapor composition: ", bubble.y_vapor)
println("Liquid and vapor densities: ",
        (bubble.rho_liquid_mol_m3, bubble.rho_vapor_mol_m3))