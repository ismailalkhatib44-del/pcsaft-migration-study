using TitanPCSAFT

m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.2230, 150.0300]
molar_mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.20, 0.80]

for phase in ("vapor", "liquid", "stable")
    state = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, molar_mass, kij, phase)
    println(phase, ": ", state)
end

bubble = bubble_point(110.0, x, m, sigma, epsilon, molar_mass, kij)
println("Bubble point: ", bubble)