using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

@testset "PC-SAFT consistency" begin
    T = 298.15
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mw = [16.0425]
    kij = zeros(1, 1)

    fixed = evaluate_pressure(
        T, 411.0, x, m, sigma, epsilon, kij
    )
    @test fixed.converged
    @test fixed.P_Pa > 0.0
    @test fixed.Z > 0.0

    state = evaluate_state(
        T, fixed.P_Pa, x, m, sigma, epsilon, mw, kij,
        "vapor"
    )
    @test state.converged
    @test isapprox(state.rho_mol_m3, 411.0; rtol=2e-7)
    @test isapprox(state.Z, fixed.Z; rtol=2e-7)
    @test length(state.phi) == 1
    @test state.phi[1] > 0.0
end

@testset "Dense root search" begin
    state = evaluate_state(
        423.15, 1.0e7,
        [1.0], [2.0020], [3.6184], [208.110],
        [44.0956], zeros(1, 1), "stable"
    )
    @test state.converged
    @test isfinite(state.rho_mol_m3)
    @test state.rho_mol_m3 > 0.0
    @test state.Z > 0.0
end

@testset "Bubble point" begin
    result = bubble_point(
        110.0, [0.5, 0.5],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [28.0134, 16.0425],
        [0.0 0.03; 0.03 0.0]
    )
    @test result.converged
    @test isapprox(sum(result.y_vapor), 1.0; atol=1e-12)
    @test result.rho_liquid_mol_m3 >
          result.rho_vapor_mol_m3 > 0.0
end

@testset "Input validation" begin
    @test_throws ArgumentError evaluate_pressure(
        -1.0, 1.0, [1.0], [1.0], [3.0], [100.0],
        zeros(1, 1)
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.0], [1.0], [3.0], [100.0],
        zeros(1, 1)
    )
end