using TitanPCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid", "stable")
    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                       mass, kij, phase)
    println(phase, ": ", s)
end

b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
println("110 K bubble point: ", b)

# Explicit pure-fluid parameters; the label is not an EOS input.
s = evaluate_state(298.15, 1e7, [1.0], [1.0], [3.7039],
                   [150.030], [16.0425], zeros(1, 1), "stable")
println("Pure methane example: ", s)