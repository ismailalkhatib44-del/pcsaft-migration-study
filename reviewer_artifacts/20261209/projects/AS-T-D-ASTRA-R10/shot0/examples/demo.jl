using PCSAFT

m = [1.2414, 1.0000]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.2230, 150.0300]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.20, 0.80]

liquid = evaluate_state(
    90.0, 150000.0, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, "liquid",
)
println("Liquid state:")
println(liquid)

if liquid.converged
    check = evaluate_pressure(
        90.0, liquid.rho_mol_m3, x, m, sigma_A, epsilon_K, kij,
    )
    println("Pressure round trip:")
    println(check)
end

bubble = bubble_point(
    110.0, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij,
)
println("Binary bubble point:")
println(bubble)