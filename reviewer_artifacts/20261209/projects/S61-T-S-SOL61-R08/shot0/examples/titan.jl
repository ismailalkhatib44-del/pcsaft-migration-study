using TitanPCSAFT

m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

for phase in ("vapor", "liquid", "stable")
    state = evaluate_state(90.0, 1.5e5, [0.2, 0.8],
                           m, sigma, epsilon, mass, kij, phase)
    println(phase, ": ", state)
end

bubble = bubble_point(110.0, [0.3, 0.7], m, sigma, epsilon, mass, kij)
println("Bubble point: ", bubble)