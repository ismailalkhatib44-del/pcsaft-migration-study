using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

const R = 8.31446261815324

@testset "PC-SAFT basic consistency" begin
    methane_m = [1.0]
    methane_sigma = [3.7039]
    methane_epsilon = [150.03]
    methane_kij = zeros(1, 1)

    dilute = evaluate_pressure(
        300.0,
        1.0,
        [1.0],
        methane_m,
        methane_sigma,
        methane_epsilon,
        methane_kij,
    )
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; rtol = 1.0e-3)
    @test isapprox(dilute.P_Pa, R * 300.0; rtol = 1.0e-3)

    state = evaluate_state(
        298.15,
        1.0e6,
        [1.0],
        methane_m,
        methane_sigma,
        methane_epsilon,
        [16.0425],
        methane_kij,
        "stable",
    )
    @test state.converged
    @test state.rho_mol_m3 > 0.0
    @test state.Z > 0.0
    @test length(state.lnphi) == 1
    @test isapprox(
        state.Z * state.rho_mol_m3 * R * 298.15,
        1.0e6;
        rtol = 1.0e-8,
    )
    @test isapprox(
        state.Sres_J_mol_K,
        (
            state.Hres_J_mol -
            state.Ares_J_mol -
            R * 298.15 * (state.Z - 1.0)
        ) / 298.15;
        rtol = 1.0e-11,
        atol = 1.0e-11,
    )

    mixture = evaluate_pressure(
        298.15,
        1000.0,
        [0.5, 0.5],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [0.0 0.03; 0.03 0.0],
    )
    @test mixture.converged
    @test isfinite(mixture.Ares_J_mol)

    @test_throws ArgumentError evaluate_state(
        -1.0,
        1.0e5,
        [1.0],
        methane_m,
        methane_sigma,
        methane_epsilon,
        [16.0425],
        methane_kij,
        "stable",
    )
end