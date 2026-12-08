using TitanPCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

for phase in ("vapor", "liquid")
    s = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, phase)
    println(phase, ": rho = ", s.rho_kg_m3, " kg/m3; Z = ", s.Z,
            "; lnphi = ", s.lnphi)
end

b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
if b.converged
    println("Bubble pressure = ", b.P_Pa / 1e5, " bar")
    println("Vapor composition = ", b.y_vapor)
    println("Log-fugacity residual = ", b.fugacity_log_residual)
else
    println(b.message)
end