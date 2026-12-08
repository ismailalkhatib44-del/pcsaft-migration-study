using TitanPCSAFT

# Explicit N2 / CH4 parameters from the supplied Titan fixture.
x = [0.20, 0.80]
m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.2230, 150.0300]
masses = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

println("Titan example: T = 90 K, P = 1.5 bar")
for phase in ("vapor", "liquid", "stable")
    result = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon,
                            masses, kij, phase)
    println(phase, ": rho = ", result.rho_mol_m3, " mol/m3; ",
            result.rho_mass_kg_m3, " kg/m3; Z = ", result.Z)
    println("  lnphi = ", result.lnphi)
end

println()
println("Binary bubble point at 110 K and x_N2 = 0.2")
bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
if bubble.converged
    println("P = ", bubble.P_Pa, " Pa")
    println("y = ", bubble.y_vapor)
    println("rho_liquid = ", bubble.rho_liquid_mol_m3, " mol/m3")
    println("rho_vapor = ", bubble.rho_vapor_mol_m3, " mol/m3")
    println("maximum log-fugacity residual = ", bubble.residual)
else
    println(bubble.message)
end