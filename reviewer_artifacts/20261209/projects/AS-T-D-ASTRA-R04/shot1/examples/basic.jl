using TitanPCSAFT

function main()
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    println("Titan N2/CH4 example: T = 90 K, P = 150000 Pa")
    for phase in ("vapor", "liquid")
        state = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, masses, kij, phase)
        println(phase, ": ", state)
        if state.converged
            closure = evaluate_pressure(
                90.0, state.rho_mol_m3, x, m, sigma, epsilon, kij,
            )
            println("Fixed-density pressure check: ", closure.P_Pa, " Pa")
        end
    end

    println()
    println("Binary bubble point at 110 K and x_N2 = 0.2")
    bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
    println(bubble)

    println()
    println("Pure methane at 298.15 K and 1 MPa")
    methane = evaluate_state(
        298.15, 1.0e6, [1.0], [1.0], [3.7039], [150.030],
        [16.0425], zeros(1, 1), "stable",
    )
    println(methane)
end

main()