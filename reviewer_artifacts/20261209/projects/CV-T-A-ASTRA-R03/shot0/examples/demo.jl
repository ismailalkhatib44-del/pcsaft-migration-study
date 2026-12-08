using TitanPCSAFT

# Explicit Titan nitrogen/methane parameters from the supplied packet.
x = [0.2, 0.8]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

for phase in ("vapor", "liquid")
    result = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, phase)
    println(phase, ": ", result)
end

bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
println("Bubble point: ", bubble)
if bubble.converged
    check = evaluate_pressure(110.0, bubble.rho_liquid_mol_m3,
        x, m, sigma, epsilon, kij)
    println("Liquid pressure check: ", check.P_Pa, " Pa")
end