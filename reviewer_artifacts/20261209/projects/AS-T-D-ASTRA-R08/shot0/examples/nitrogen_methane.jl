using TitanPCSAFT

# Supplied Titan parameters; these values are example inputs, not model defaults.
x = [0.2, 0.8]
m = [1.2414, 1.0000]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.2230, 150.0300]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

T = 110.0
P = 1.0e5

for phase in ("vapor", "liquid", "stable")
    state = evaluate_state(
        T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
    )
    println(
        phase, ": rho = ", state.rho_mol_m3, " mol/m3; ",
        state.rho_kg_m3, " kg/m3; Z = ", state.Z,
        "; lnphi = ", state.lnphi
    )
    back = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    println("  Pressure round trip: ", back.P_Pa, " Pa")
    println("  Ares = ", state.Ares_J_mol, " J/mol")
    println("  Hres = ", state.Hres_J_mol, " J/mol")
    println("  Sres(T,rho) = ", state.Sres_J_mol_K, " J/(mol K)")
    println("  Sres(T,P) = ", state.Sres_PT_J_mol_K, " J/(mol K)")
end

bubble = bubble_point(
    T, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
if bubble.converged
    println("Bubble pressure: ", bubble.P_Pa, " Pa")
    println("Vapor composition: ", bubble.y_vapor)
    println("Liquid molar density: ", bubble.rho_liquid_mol_m3, " mol/m3")
    println("Vapor molar density: ", bubble.rho_vapor_mol_m3, " mol/m3")
else
    println("Bubble calculation did not converge: ", bubble.message)
end