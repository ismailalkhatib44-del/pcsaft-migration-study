using TitanPCSAFT

# Explicit Titan parameters from the supplied database slice.
m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.2230, 150.0300]
masses = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid", "stable")
    s = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, phase)
    println(phase, ": ", s)
end

s = evaluate_state(298.15, 2.0e6, [0.5, 0.5],
                   m, sigma, epsilon, masses, kij, "stable")
if s.converged
    println("Fixed-density pressure round trip: ",
            evaluate_pressure(298.15, s.rho_mol_m3, [0.5, 0.5],
                              m, sigma, epsilon, kij))
end

b = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
println("110 K bubble point: ", b)