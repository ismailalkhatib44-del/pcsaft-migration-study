using GrossPCSAFT

# Explicit N2/CH4 parameters from the supplied fixture.
m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
x = [0.5, 0.5]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")
println(state)

pressure = evaluate_pressure(298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)
println(pressure)

# Propane/n-hexane isothermal bubble point.
bubble = bubble_point(
    300.0, [0.5, 0.5],
    [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
    [44.0956, 86.1754], zeros(2, 2))
println(bubble)