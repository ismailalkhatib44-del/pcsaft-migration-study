using PCSAFT

# Explicit methane/propane parameters from the assigned material.
m = [1.0000, 2.0020]
sigma_A = [3.7039, 3.6184]
epsilon_K = [150.030, 208.110]
molar_mass_g_mol = [16.0425, 44.0956]
kij = zeros(2, 2)
x = [0.4, 0.6]

println("Fixed-density calculation:")
println(evaluate_pressure(300.0, 100.0, x, m, sigma_A, epsilon_K, kij))

println("\nHomogeneous vapor state:")
println(evaluate_state(300.0, 1.0e6, x, m, sigma_A, epsilon_K,
                       molar_mass_g_mol, kij, "vapor"))

println("\nPropane/n-hexane bubble point:")
println(bubble_point(
    300.0, [0.5, 0.5],
    [2.0020, 3.0576],
    [3.6184, 3.7983],
    [208.110, 236.770],
    [44.0956, 86.1754],
    zeros(2, 2)
))