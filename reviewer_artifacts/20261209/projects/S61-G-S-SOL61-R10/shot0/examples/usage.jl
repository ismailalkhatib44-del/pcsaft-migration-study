using GrossPCSAFT

# N2/CH4 frozen explicit parameters; SI state inputs.
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.03]
molar_mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(298.15, 8.0e6, x, m, sigma_A, epsilon_K,
                       molar_mass, kij, "stable")
println(state)

pressure = evaluate_pressure(298.15, state.rho_mol_m3, x, m,
                             sigma_A, epsilon_K, kij)
println(pressure)

# Propane/n-hexane binary bubble point.
bubble = bubble_point(300.0, [0.4, 0.6],
                      [2.0020, 3.0576], [3.6184, 3.7983],
                      [208.11, 236.77], [44.0956, 86.1754],
                      zeros(2, 2))
println(bubble)