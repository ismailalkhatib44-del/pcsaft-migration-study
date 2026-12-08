using PCSAFT

T = 298.15
P = 8.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
println(state)

pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
println(pressure)

bubble = bubble_point(
    300.0, [0.5, 0.5], [2.0020, 3.0576], [3.6184, 3.7983],
    [208.11, 236.77], [44.0956, 86.1754], zeros(2, 2))
println(bubble)