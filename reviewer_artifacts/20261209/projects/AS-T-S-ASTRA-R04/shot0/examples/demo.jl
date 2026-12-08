using TitanPCSAFT

# Explicit Titan parameters from the supplied source database.
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid", "stable")
    s = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, phase)
    println((phase=phase, density_kg_m3=s.rho_mass_kg_m3,
             Z=s.Z, lnphi=s.lnphi))
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    println((recovered_pressure_Pa=p.P_Pa, converged=p.converged))
end

b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
println(b)