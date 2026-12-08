using Test

include("../src/PCSAFT.jl")
using .PCSAFT

@testset "PCSAFT smoke tests" begin
    kij1 = zeros(1, 1)

    zero_density = evaluate_pressure(
        300.0, 0.0, [1.0], [1.0], [3.7039], [150.03], kij1
    )
    @test zero_density.converged
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0

    fixed = evaluate_pressure(
        298.15, 400.0, [1.0], [1.0], [3.7039], [150.03], kij1
    )
    @test fixed.converged
    @test isfinite(fixed.P_Pa)
    @test fixed.P_Pa > 0.0
    @test isfinite(fixed.Z)
    @test isfinite(fixed.Ares_J_mol)

    state = evaluate_state(
        298.15,
        1.0e6,
        [2.0],
        [1.0],
        [3.7039],
        [150.03],
        [16.0425],
        kij1,
        "stable",
    )
    @test state.converged
    @test state.rho_mol_m3 > 0.0
    @test state.rho_mass_kg_m3 > 0.0
    @test isfinite(state.Hres_J_mol)
    @test isfinite(state.Sres_J_mol_K)
    @test length(state.phi) == 1
    @test state.phi[1] > 0.0

    mixture = evaluate_pressure(
        298.15,
        800.0,
        [1.0, 1.0],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [0.0 0.03; 0.03 0.0],
    )
    @test mixture.converged
    @test mixture.P_Pa > 0.0
end