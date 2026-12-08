using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

@testset "PC-SAFT fixed-density identity" begin
    T = 298.15
    rho = 411.07
    result = evaluate_pressure(
        T, rho, [1.0], [1.0], [3.7039], [150.03], zeros(1, 1)
    )
    @test result.converged
    @test isapprox(
        result.P_Pa,
        rho * 8.31446261815324 * T * result.Z;
        rtol=2e-13,
    )
    @test result.Z < 1.0
    @test result.Ares_J_mol < 0.0
end

@testset "Public methane state" begin
    state = evaluate_state(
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
    @test state.converged
    @test isapprox(state.rho_mol_m3, 411.07; rtol=3e-3)
    @test isapprox(state.Z, 0.9813; rtol=3e-3)
    @test isapprox(state.Ares_J_mol, -46.8815; rtol=5e-3)
    @test isapprox(state.Hres_J_mol, -163.74; rtol=5e-3)
    @test isapprox(state.Sres_J_mol_K, -0.2367; rtol=5e-3)
    @test isapprox(state.rho_mass_kg_m3, 6.59; rtol=5e-3)
end

@testset "Binary mixture and validation" begin
    kij = [0.0 0.03; 0.03 0.0]
    state = evaluate_state(
        298.15,
        2.0e6,
        [0.5, 0.5],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [28.0134, 16.0425],
        kij,
        "stable",
    )
    @test state.converged
    @test length(state.lnphi) == 2
    @test all(isfinite, state.lnphi)
    @test isapprox(state.rho_mol_m3, 822.09; rtol=4e-3)
    @test isapprox(state.Sres_J_mol_K, -0.4103; rtol=5e-3)

    @test_throws ArgumentError evaluate_pressure(
        -1.0,
        100.0,
        [1.0],
        [1.0],
        [3.7],
        [150.0],
        zeros(1, 1),
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0,
        100.0,
        [0.8],
        [1.0],
        [3.7],
        [150.0],
        zeros(1, 1),
    )
end