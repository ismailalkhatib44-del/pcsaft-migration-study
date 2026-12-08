using PCSAFT

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma_A = [3.7039]
epsilon_K = [150.03]
mass_g_mol = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(T, P, x, m, sigma_A, epsilon_K, mass_g_mol, kij, "stable")
println(state)
if state.converged
    println(evaluate_pressure(T, state.rho_mol_m3, x, m, sigma_A, epsilon_K, kij))
    println("Fugacity coefficients: ", exp.(state.lnphi))
end

bubble = bubble_point(
    300.0, [0.5, 0.5],
    [2.0020, 3.0576], [3.6184, 3.7983], [208.11, 236.77],
    [44.0956, 86.1754], zeros(2, 2),
)
println(bubble)