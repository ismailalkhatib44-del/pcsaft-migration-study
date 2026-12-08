using TitanPCSAFT

m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.2230, 150.0300]
masses = [28.0134, 16.0425]
kij = [0.0 0.030; 0.030 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid", "stable")
    state = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, phase)
    if state.converged
        println(
            phase, ": rho = ", round(state.rho_mol_m3; digits = 6), " mol/m^3",
            ", mass density = ", round(state.rho_mass_kg_m3; digits = 6), " kg/m^3",
            ", Z = ", round(state.Z; digits = 8),
        )
        println(
            "  Ares = ", state.Ares_J_mol, " J/mol",
            ", Hres = ", state.Hres_J_mol, " J/mol",
            ", Sres(rho,T) = ", state.Sres_J_mol_K, " J/(mol K)",
        )
        pressure = evaluate_pressure(
            90.0, state.rho_mol_m3, x, m, sigma, epsilon, kij,
        )
        println("  pressure round trip = ", pressure.P_Pa, " Pa")
    else
        println(phase, ": ", state.reason)
    end
end

bubble = bubble_point(110.0, [0.1, 0.9], m, sigma, epsilon, masses, kij)
if bubble.converged
    println(
        "110 K bubble point: P = ", bubble.P_Pa / 1.0e5,
        " bar, y = ", bubble.y_vapor,
    )
    println(
        "  rho_L = ", bubble.rho_liquid_mol_m3,
        ", rho_V = ", bubble.rho_vapor_mol_m3, " mol/m^3",
    )
else
    println("Bubble calculation unsuccessful: ", bubble.reason)
end