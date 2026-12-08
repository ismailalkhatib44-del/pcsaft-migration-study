using TitanPCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
masses = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid", "stable")
    state = evaluate_state(
        90.0, 150000.0, x, m, sigma, epsilon, masses, kij, phase,
    )
    println("90 K, 1.5 bar, phase = ", phase)
    if state.converged
        println("  molar density = ", state.rho_mol_m3, " mol/m^3")
        println("  mass density  = ", state.rho_kg_m3, " kg/m^3")
        println("  Z             = ", state.Z)
        println("  ln(phi)       = ", state.lnphi)
        check = evaluate_pressure(
            90.0, state.rho_mol_m3, x, m, sigma, epsilon, kij,
        )
        println("  recovered P   = ", check.P_Pa, " Pa")
    else
        println("  calculation failed: ", state.message)
    end
end

bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
println("110 K binary bubble point")
if bubble.converged
    println("  P = ", bubble.P_Pa / 1.0e5, " bar")
    println("  vapor mole fractions = ", bubble.y_vapor)
    println("  liquid density = ", bubble.rho_liquid_mol_m3, " mol/m^3")
    println("  vapor density  = ", bubble.rho_vapor_mol_m3, " mol/m^3")
    println("  log-fugacity residual = ", bubble.log_fugacity_residual)
else
    println("  calculation failed: ", bubble.message)
end