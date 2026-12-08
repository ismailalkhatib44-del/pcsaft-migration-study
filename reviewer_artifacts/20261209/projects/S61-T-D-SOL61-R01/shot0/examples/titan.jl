using PCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
energy = [89.223, 150.030]
masses = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid", "stable")
    s = evaluate_state(90.0, 1.5e5, x, m, sigma, energy, masses, kij, phase)
    if s.converged
        println(phase, ": rho = ", s.rho_kg_m3, " kg/m3; Z = ", s.Z)
        println("  lnphi = ", s.lnphi)
        println("  Ares = ", s.Ares_J_mol, " J/mol")
        println("  Hres = ", s.Hres_J_mol, " J/mol")
        println("  Sres at fixed density = ", s.Sres_J_mol_K, " J/(mol K)")
        p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, energy, kij)
        println("  pressure round trip = ", p.P_Pa, " Pa")
    else
        println(phase, ": ", s.message)
    end
end

b = bubble_point(110.0, x, m, sigma, energy, masses, kij)
if b.converged
    println("Bubble pressure at 110 K = ", b.P_Pa / 1.0e5, " bar")
    println("Vapor composition = ", b.y_vapor)
    println("Liquid density = ", b.rho_liquid_mol_m3, " mol/m3")
    println("Vapor density = ", b.rho_vapor_mol_m3, " mol/m3")
else
    println("Bubble calculation: ", b.message)
end