using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

@testset "PC-SAFT fixed-density and state interfaces" begin
    T = 298.15
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    kij = zeros(1, 1)

    fixed = evaluate_pressure(T, 411.07, x, m, sigma, epsilon, kij)
    @test fixed.converged
    @test isapprox(fixed.P_Pa, 1.0e6; rtol=5.0e-3)
    @test isapprox(fixed.Z, 0.9813; rtol=5.0e-3)
    @test isapprox(fixed.Ares_J_mol, -46.8815; rtol=8.0e-3)

    state = evaluate_state(
        T, 1.0e6, x, m, sigma, epsilon, mass, kij, "stable",
    )
    @test state.converged
    @test isapprox(state.rho_mol_m3, 411.07; rtol=5.0e-3)
    @test isapprox(state.Z, 0.9813; rtol=5.0e-3)
    @test isapprox(state.Hres_J_mol, -163.74; rtol=1.0e-2)
    @test isapprox(state.Sres_J_mol_K, -0.2367; rtol=1.5e-2)
    @test length(state.lnphi) == 1
    @test isapprox(
        1.0e6,
        state.rho_mol_m3 * PCSAFT.R_GAS * T * state.Z;
        rtol=2.0e-7,
    )
end

@testset "Mixture symmetry and validation" begin
    T = 298.15
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    kij = [0.0 0.03; 0.03 0.0]

    result = evaluate_pressure(T, 3431.49, x, m, sigma, epsilon, kij)
    @test result.converged
    @test isapprox(result.P_Pa, 8.0e6; rtol=1.0e-2)
    @test isapprox(result.Z, 0.9405; rtol=1.0e-2)

    reversed = evaluate_pressure(
        T,
        3431.49,
        reverse(x),
        reverse(m),
        reverse(sigma),
        reverse(epsilon),
        reverse(kij; dims=(1, 2)),
    )
    @test isapprox(result.P_Pa, reversed.P_Pa; rtol=1.0e-12)

    @test_throws ArgumentError evaluate_pressure(
        -1.0, 100.0, [1.0], [1.0], [3.0], [100.0], zeros(1, 1),
    )
    @test_throws DimensionMismatch evaluate_pressure(
        T, 100.0, [0.5, 0.5], [1.0], sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        T, 100.0, x, m, sigma, epsilon, [0.0 0.1; 0.0 0.0],
    )
end