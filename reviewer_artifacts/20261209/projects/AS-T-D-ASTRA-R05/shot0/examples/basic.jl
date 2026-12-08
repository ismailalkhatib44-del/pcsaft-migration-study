using TitanPCSAFT

m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.2230, 150.0300]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid")
    state = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, phase)
    println(phase, ": ", state)
    if state.converged
        check = evaluate_pressure(
            90.0, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        println("Pressure round trip: ", check.P_Pa, " Pa")
    end
end

bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
println("Bubble point at 110 K: ", bubble)