using TitanPCSAFT

# Explicit Titan N2/CH4 parameters from the supplied database.
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid")
    state = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, phase)
    println(phase, ": ", state)
    check = evaluate_pressure(90.0, state.rho_mol_m3, x, m, sigma, epsilon, kij)
    println("pressure round trip: ", check.P_Pa, " Pa")
end

bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
println("110 K bubble point: ", bubble)