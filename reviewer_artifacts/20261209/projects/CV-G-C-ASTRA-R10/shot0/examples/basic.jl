using GrossPCSAFT

# Nitrogen/methane, with explicit parameters from the supplied study fixture.
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(298.15, 8.0e6, x, m, sigma, epsilon, mass, kij, "stable")
println(state)
if state.converged
    println(evaluate_pressure(298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij))
    println("Fugacity coefficients: ", exp.(state.lnphi))
end

# Propane/n-hexane bubble point.
bubble = bubble_point(
    350.0, [0.4, 0.6], [2.0020, 3.0576], [3.6184, 3.7983],
    [208.11, 236.77], [44.0956, 86.1754], zeros(2, 2)
)
println(bubble)