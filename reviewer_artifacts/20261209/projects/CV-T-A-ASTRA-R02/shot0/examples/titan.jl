using TitanPCSAFT

# Explicit Titan parameter set, component order N2, CH4.
x = [0.2, 0.8]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

for phase in ("vapor", "liquid")
    state = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, phase)
    println((phase = phase, rho_mol_m3 = state.rho_mol_m3,
             rho_kg_m3 = state.rho_mass_kg_m3, Z = state.Z,
             lnphi = state.lnphi, converged = state.converged))
end

bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
println(bubble)