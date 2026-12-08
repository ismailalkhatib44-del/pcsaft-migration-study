using PCSAFT

# Explicit N2/CH4 study parameters. This package has no compound database.
m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.03]
mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.5, 0.5]

state = evaluate_state(
    298.15, 8.0e6, x, m, sigma_A, epsilon_K, mass_g_mol, kij, "stable")
println("Homogeneous state: ", state)

if state.converged
    pressure = evaluate_pressure(
        298.15, state.rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    println("Pressure round trip: ", pressure)
    println("Fugacity coefficients: ", exp.(state.lnphi))
end

# Binary propane/hexane bubble point at specified liquid composition.
bubble = bubble_point(
    350.0, [0.4, 0.6],
    [2.0020, 3.0576],
    [3.6184, 3.7983],
    [208.11, 236.77],
    [44.0956, 86.1754],
    zeros(2, 2))
println("Bubble point: ", bubble)

# Pure methane: vectors of length one and a 1 by 1 interaction matrix.
methane = evaluate_state(
    298.15, 1.0e6, [1.0], [1.0], [3.7039], [150.03],
    [16.0425], zeros(1, 1), "stable")
println("Pure methane: ", methane)