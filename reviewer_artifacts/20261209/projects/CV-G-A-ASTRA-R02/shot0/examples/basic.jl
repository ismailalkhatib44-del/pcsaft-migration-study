using PCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 8.0e6, [0.5, 0.5],
    m, sigma, epsilon, mass, kij, "stable"
)
println("Molar density: ", state.rho_mol_m3, " mol/m3")
println("Compressibility: ", state.Z)
println("Fugacity coefficients: ", exp.(state.lnphi))
println("Residual enthalpy: ", state.Hres_J_mol, " J/mol")
println("Residual entropy at T,rho: ", state.Sres_J_mol_K, " J/(mol K)")
println("Residual entropy at T,P: ", state.Sres_TP_J_mol_K, " J/(mol K)")

pressure = evaluate_pressure(
    298.15, state.rho_mol_m3, [0.5, 0.5],
    m, sigma, epsilon, kij
)
println("Recovered pressure: ", pressure.P_Pa, " Pa")

bubble = bubble_point(
    110.0, [0.5, 0.5], m, sigma, epsilon, mass, kij
)
if bubble.converged
    println("Bubble pressure: ", bubble.P_Pa, " Pa")
    println("Vapor composition: ", bubble.y_vapor)
else
    println(bubble.message)
end