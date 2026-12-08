using TitanPCSAFT

n2 = evaluate_state(298.15, 1e6, [1.0], [1.2414], [3.2992],
                    [89.223], [28.0134], zeros(1, 1), "stable")
println("Pure nitrogen: ", n2)

x = [0.2, 0.8]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

for phase in ("vapor", "liquid", "stable")
    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, phase)
    println(phase, ": density = ", s.rho_mol_m3,
            " mol/m³; Z = ", s.Z, "; lnphi = ", s.lnphi)
end

bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
if bubble.converged
    println("Bubble pressure = ", bubble.P_Pa, " Pa; y = ", bubble.y_vapor)
else
    println("Bubble calculation failed: ", bubble.message)
end