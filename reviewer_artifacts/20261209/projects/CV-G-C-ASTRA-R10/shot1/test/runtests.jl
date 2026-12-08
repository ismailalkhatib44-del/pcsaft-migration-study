using Test
using GrossPCSAFT

include("public_cases.jl")

@testset "Input validation and ideal limit" begin
    m, sigma, epsilon, mass = [1.0], [3.7039], [150.03], [16.0425]
    kij = zeros(1, 1)
    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e5, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.8], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [1.0], m, sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 2.0], [3.5, 3.8],
        [150.0, 200.0], [0.0 0.03; 0.04 0.0])
    zero_state = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, kij)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_state(300.0, 0.01, [1.0], m, sigma, epsilon, mass, kij, "vapor")
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
    @test abs(dilute.lnphi[1]) < 1.0e-8
end

@testset "Public rounded densities, entropy, and pressure closure" begin
    for c in public_cases()
        s = evaluate_state(c.T, c.P, c.x, c.m, c.sigma, c.epsilon,
                           c.mass, c.kij, "stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, c.rho; rtol=5.0e-4, atol=0.03)
            @test isapprox(s.Z, c.Z; rtol=5.0e-4, atol=6.0e-5)
            @test abs(s.Sres_J_mol_K - c.S) <= 0.005 + 0.005 * abs(c.S)
            fixed = evaluate_pressure(c.T, s.rho_mol_m3, c.x,
                                      c.m, c.sigma, c.epsilon, c.kij)
            @test fixed.converged
            @test isapprox(fixed.P_Pa, c.P; rtol=2.0e-8, atol=3.0e-5)
        end
    end
end

@testset "Thermodynamic derivatives and component ordering" begin
    T, P = 330.0, 4.0e6
    x = [0.37, 0.63]
    m = [1.37, 2.41]
    sigma = [3.42, 3.91]
    epsilon = [137.0, 227.0]
    mass = [24.0, 67.0]
    kij = [0.0 0.043; 0.043 0.0]
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    @test s.converged
    if s.converged
        delta = 1.0e-5
        plus = evaluate_pressure(T, s.rho_mol_m3 * exp(delta), x, m, sigma, epsilon, kij)
        minus = evaluate_pressure(T, s.rho_mol_m3 * exp(-delta), x, m, sigma, epsilon, kij)
        z_derivative = 1.0 + (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * delta * R * T)
        @test isapprox(s.Z, z_derivative; rtol=2.0e-7, atol=2.0e-8)

        dt = 0.003
        tp = evaluate_pressure(T + dt, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        tm = evaluate_pressure(T - dt, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        at = (tp.Ares_J_mol / (R * (T + dt)) -
              tm.Ares_J_mol / (R * (T - dt))) / (2.0 * dt)
        h_derivative = R * T * (-T * at + s.Z - 1.0)
        @test isapprox(s.Hres_J_mol, h_derivative; rtol=2.0e-7, atol=2.0e-5)

        # Same-density entropy is -d(Ares)/dT at fixed molar density.
        s_derivative = -(tp.Ares_J_mol - tm.Ares_J_mol) / (2.0 * dt)
        @test isapprox(s.Sres_J_mol_K, s_derivative; rtol=2.0e-7, atol=2.0e-7)
        @test isapprox(s.Sres_TP_J_mol_K, s.Sres_J_mol_K + R * log(s.Z);
                       rtol=1.0e-12, atol=1.0e-12)
        @test isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                       s.Ares_J_mol + R * T * (s.Z - 1.0);
                       rtol=1.0e-12, atol=1.0e-8)
        @test isapprox(s.Gres_J_mol, s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
                       rtol=1.0e-12, atol=1.0e-8)
        @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T);
                       rtol=1.0e-12, atol=1.0e-12)

        reversed = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                                  reverse(epsilon), reverse(mass), kij[[2, 1], [2, 1]], "stable")
        @test reversed.converged
        @test isapprox(s.rho_mol_m3, reversed.rho_mol_m3; rtol=1.0e-10)
        @test isapprox(s.Hres_J_mol, reversed.Hres_J_mol; rtol=1.0e-10)
        @test isapprox(s.Sres_J_mol_K, reversed.Sres_J_mol_K; rtol=1.0e-10)
        @test all(isapprox.(s.lnphi, reverse(reversed.lnphi); rtol=1.0e-9, atol=1.0e-10))
    end
end

@testset "Pure saturation and binary bubble fugacities" begin
    pure = bubble_point(150.0, [1.0], [1.0], [3.7039], [150.03], [16.0425], zeros(1, 1))
    @test pure.converged
    if pure.converged
        @test pure.rho_liquid_mol_m3 > pure.rho_vapor_mol_m3
        liquid = evaluate_state(150.0, pure.P_Pa, [1.0], [1.0], [3.7039],
                                [150.03], [16.0425], zeros(1, 1), "liquid")
        vapor = evaluate_state(150.0, pure.P_Pa, [1.0], [1.0], [3.7039],
                               [150.03], [16.0425], zeros(1, 1), "vapor")
        @test liquid.converged && vapor.converged
        @test abs(liquid.lnphi[1] - vapor.lnphi[1]) < 1.0e-7
    end

    T = 350.0
    x = [0.4, 0.6]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    bubble = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=2.0e-15)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(T, bubble.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        vapor = evaluate_state(T, bubble.P_Pa, bubble.y_vapor, m, sigma,
                               epsilon, mass, kij, "vapor")
        @test liquid.converged && vapor.converged
        residual = log.(x) .+ liquid.lnphi .- log.(bubble.y_vapor) .- vapor.lnphi
        @test maximum(abs.(residual)) < 1.0e-6
        for (composition, density) in ((x, bubble.rho_liquid_mol_m3),
                                      (bubble.y_vapor, bubble.rho_vapor_mol_m3))
            fixed = evaluate_pressure(T, density, composition, m, sigma, epsilon, kij)
            @test isapprox(fixed.P_Pa, bubble.P_Pa; rtol=2.0e-8, atol=3.0e-5)
        end
    end
end