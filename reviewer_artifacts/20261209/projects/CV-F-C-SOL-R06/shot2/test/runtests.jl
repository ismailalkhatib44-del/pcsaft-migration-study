using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

@testset "PC-SAFT core" begin
    methane = evaluate_state(
        298.15,
        1.0e6,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        [16.0425],
        zeros(1, 1),
        "stable",
    )

    @test methane.converged
    @test isapprox(
        methane.rho_mol_m3,
        411.07;
        rtol=0.01
    )
    @test isapprox(
        methane.Z,
        0.9813;
        rtol=0.01
    )
    @test length(methane.phi) == 1
    @test methane.phi[1] > 0.0

    fixed = evaluate_pressure(
        298.15,
        methane.rho_mol_m3,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        zeros(1, 1),
    )

    @test fixed.converged
    @test isapprox(
        fixed.P_Pa,
        1.0e6;
        rtol=1.0e-6
    )

    dilute = evaluate_pressure(
        300.0,
        0.0,
        [1.0],
        [1.0],
        [3.7],
        [150.0],
        zeros(1, 1),
    )

    @test dilute.converged
    @test dilute.Z == 1.0
    @test dilute.Ares_J_mol == 0.0

    mixture = evaluate_pressure(
        298.15,
        1000.0,
        [0.5, 0.5],
        [1.2, 1.0],
        [3.3, 3.7],
        [89.2, 150.0],
        [0.0 0.03; 0.03 0.0],
    )

    @test mixture.converged
    @test isfinite(mixture.P_Pa)

    @test_throws ArgumentError evaluate_pressure(
        -1.0,
        1.0,
        [1.0],
        [1.0],
        [3.7],
        [150.0],
        zeros(1, 1),
    )

    @test_throws ArgumentError evaluate_pressure(
        300.0,
        1.0,
        [-1.0],
        [1.0],
        [3.7],
        [150.0],
        zeros(1, 1),
    )

    @test_throws ArgumentError evaluate_pressure(
        300.0,
        1.0,
        [1.0, 1.0],
        [1.0, 1.0],
        [3.7, 3.7],
        [150.0, 150.0],
        [0.0 0.01; 0.02 0.0],
    )

    @test_throws ArgumentError evaluate_pressure(
        300.0,
        1.0,
        [1.0],
        [1.0],
        [3.7],
        [150.0],
        reshape([0.1], 1, 1),
    )
end