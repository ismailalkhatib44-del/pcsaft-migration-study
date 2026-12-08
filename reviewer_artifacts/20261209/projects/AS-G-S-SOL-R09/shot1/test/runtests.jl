using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFTModern.jl"))
using .PCSAFTModern

@testset "PC-SAFT smoke tests" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    kij = zeros(1, 1)

    fixed = evaluate_pressure(
        298.15,
        411.07,
        [1.0],
        m,
        sigma,
        epsilon,
        kij,
    )
    @test fixed.converged
    @test 0.9 < fixed.Z < 1.05
    @test fixed.Ares_J_mol < 0

    state = evaluate_state(
        298.15,
        1.0e6,
        [1.0],
        m,
        sigma,
        epsilon,
        mass,
        kij,
        "stable",
    )
    @test state.converged
    @test isapprox(
        state.rho_mol_m3,
        411.07;
        rtol=0.02,
    )
    @test isapprox(
        state.Sres_J_mol_K,
        -0.2367;
        atol=0.0062,
    )
    @test length(state.phi) == 1

    @test_throws ArgumentError evaluate_state(
        -1.0,
        1.0e5,
        [1.0],
        m,
        sigma,
        epsilon,
        mass,
        kij,
        "stable",
    )
end