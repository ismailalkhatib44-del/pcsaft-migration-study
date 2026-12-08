using TitanPCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
masses = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid")
    state = evaluate_state(110.0, 5e5, x, m, sigma, epsilon,
                           masses, kij, phase)
    println((phase=phase, converged=state.converged,
             rho_mol_m3=state.rho_mol_m3, Z=state.Z,
             lnphi=state.lnphi))
end

bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
println(bubble)