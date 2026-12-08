using TitanPCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

println("Room-temperature mixture:")
println(evaluate_state(298.15, 2.0e6, [0.5, 0.5],
                       m, sigma, epsilon, mass, kij, "stable"))

println("Original Titan demo conditions, explicit parameters:")
for phase in ("vapor", "liquid")
    println(phase)
    println(evaluate_state(90.0, 1.5e5, [0.2, 0.8],
                           m, sigma, epsilon, mass, kij, phase))
end

println("Binary bubble point at 110 K:")
println(bubble_point(110.0, [0.2, 0.8], m, sigma, epsilon, mass, kij))