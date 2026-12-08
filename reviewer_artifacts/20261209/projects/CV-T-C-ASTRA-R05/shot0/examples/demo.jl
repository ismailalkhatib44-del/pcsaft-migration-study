using TitanPCSAFT

x = [0.2, 0.8]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

for phase in ("vapor", "liquid", "stable")
    state = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                           mass, kij, phase)
    println(phase, ": ", state)
    if state.converged
        check = evaluate_pressure(90.0, state.rho_mol_m3,
                                  x, m, sigma, epsilon, kij)
        println("Recovered pressure (Pa): ", check.P_Pa)
    end
end

println("Binary bubble point at 110 K:")
println(bubble_point(110.0, x, m, sigma, epsilon, mass, kij))