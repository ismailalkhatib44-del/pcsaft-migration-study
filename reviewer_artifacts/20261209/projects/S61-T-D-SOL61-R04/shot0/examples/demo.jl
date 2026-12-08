include(joinpath(@__DIR__, "..", "src", "TitanPCSAFT.jl"))
using .TitanPCSAFT

m = [1.2414, 1.0000]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.2230, 150.0300]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

for phase in ("vapor", "liquid")
    result = evaluate_state(
        90.0, 1.5e5, [0.2, 0.8],
        m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase,
    )
    if result.converged
        println(phase, ": rho = ", result.rho_mol_m3,
                " mol/m^3; mass density = ", result.rho_kg_m3,
                " kg/m^3; Z = ", result.Z)
    else
        println(phase, ": ", result.message)
    end
end

result = bubble_point(
    110.0, [0.1, 0.9],
    m, sigma_A, epsilon_K, molar_mass_g_mol, kij,
)
if result.converged
    println("Bubble pressure = ", result.P_Pa / 1e5, " bar")
    println("Vapor mole fractions = ", result.y_vapor)
    println("Liquid density = ", result.rho_liquid_mol_m3, " mol/m^3")
    println("Vapor density = ", result.rho_vapor_mol_m3, " mol/m^3")
else
    println("Bubble calculation: ", result.message)
end