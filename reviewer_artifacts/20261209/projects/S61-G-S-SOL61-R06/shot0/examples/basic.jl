using PCSAFTModern

# Explicit N2/CH4 parameters from the supplied fixture.
x = [0.5, 0.5]
m = [1.2414, 1.0000]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.030; 0.030 0.0]

state = evaluate_state(
    298.15, 8.0e6, x, m, sigma_A, epsilon_K, mass_g_mol, kij, "stable",
)
@assert state.converged
println(state)

fixed = evaluate_pressure(
    298.15, state.rho_mol_m3, x, m, sigma_A, epsilon_K, kij,
)
println(fixed)

# Propane/n-hexane isothermal bubble calculation.
bubble = bubble_point(
    300.0, [0.4, 0.6],
    [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
    [44.0956, 86.1754], zeros(2, 2),
)
println(bubble)