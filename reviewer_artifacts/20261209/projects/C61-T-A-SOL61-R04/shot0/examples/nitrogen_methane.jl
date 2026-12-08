using TitanPCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
masses = [28.0134, 16.0425]
kij = [0.0 0.030; 0.030 0.0]

gas = evaluate_state(298.15, 2e6, [0.5, 0.5], m, sigma,
                     epsilon, masses, kij, "stable")
println("State: ", gas)

for x1 in (0.2, 0.5, 0.8)
    bubble = bubble_point(110.0, [x1, 1.0-x1], m, sigma,
                         epsilon, masses, kij)
    println("Liquid x1 = ", x1, ": ", bubble)
end