using PCSAFT

# Explicit N2 / CH4 parameters from the supplied fixture.
m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.03]
mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.5, 0.5]

state = evaluate_state(
    298.15, 8e6, x, m, sigma_A, epsilon_K, mass_g_mol, kij, "stable",
)
println(state)
if state.converged
    println("Fugacity coefficients: ", exp.(state.lnphi))
    println("Residual entropy at equal T and density: ", state.Sres_J_mol_K)
    println("Residual entropy at equal T and P: ", state.Sres_PT_J_mol_K)
    println(evaluate_pressure(
        298.15, state.rho_mol_m3, x, m, sigma_A, epsilon_K, kij,
    ))
end

# Predictive propane / n-hexane binary bubble calculation.
bubble = bubble_point(
    330.0, [0.5, 0.5],
    [2.0020, 3.0576], [3.6184, 3.7983], [208.11, 236.77],
    [44.0956, 86.1754], zeros(2, 2),
)
println(bubble)