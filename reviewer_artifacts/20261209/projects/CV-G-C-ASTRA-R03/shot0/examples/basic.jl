using GrossPCSAFT

# Explicit N2 / methane parameters from the supplied fixture.
x = [0.4, 0.6]
m = [1.2414, 1.0000]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.030; 0.030 0.0]

state = evaluate_state(300.0, 5.0e6, x, m, sigma_A, epsilon_K,
                       mass, kij, "stable")
println(state)

if state.converged
    pressure = evaluate_pressure(300.0, state.rho_mol_m3, x,
                                 m, sigma_A, epsilon_K, kij)
    println(pressure)
    println("Fugacity coefficients: ", exp.(state.lnphi))
end

# Propane / n-hexane binary bubble point.
bubble = bubble_point(330.0, [0.5, 0.5],
                      [2.0020, 3.0576],
                      [3.6184, 3.7983],
                      [208.110, 236.770],
                      [44.0956, 86.1754],
                      zeros(2,2))
println(bubble)