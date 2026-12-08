using Test
using TitanPCSAFT

@testset "TitanPCSAFT" begin
    n2_m = [1.2414]
    n2_sigma = [3.2992]
    n2_epsilon = [89.223]
    n2_mass = [28.0134]
    pure_kij = zeros(1, 1)

    pressure = evaluate_pressure(
        298.15, 404.64, [1.0],
        n2_m, n2_sigma, n2_epsilon, pure_kij,
    )
    @test pressure.converged
    @test isfinite(pressure.P_Pa)
    @test isapprox(pressure.P_Pa, 1.0e6; rtol=5.0e-3)
    @test isapprox(pressure.Z, 0.9969; atol=5.0e-3)

    state = evaluate_state(
        298.15, 1.0e6, [1.0],
        n2_m, n2_sigma, n2_epsilon,
        n2_mass, pure_kij, "stable",
    )
    @test state.converged
    @test isapprox(state.rho_mol_m3, 404.64; rtol=5.0e-3)
    @test length(state.lnphi) == 1
    @test state.rho_kg_m3 > 0.0

    roundtrip = evaluate_pressure(
        298.15, state.rho_mol_m3, [1.0],
        n2_m, n2_sigma, n2_epsilon, pure_kij,
    )
    @test roundtrip.converged
    @test isapprox(roundtrip.P_Pa, 1.0e6; rtol=1.0e-7)

    ideal = evaluate_pressure(
        298.15, 1.0e-3, [1.0],
        n2_m, n2_sigma, n2_epsilon, pure_kij,
    )
    @test ideal.converged
    @test isapprox(ideal.Z, 1.0; atol=1.0e-6)

    @test_throws ArgumentError evaluate_pressure(
        -1.0, 10.0, [1.0],
        n2_m, n2_sigma, n2_epsilon, pure_kij,
    )
    @test_throws DimensionMismatch evaluate_state(
        298.15, 1.0e6, [0.5, 0.5],
        [1.0], [3.0, 3.0], [100.0, 100.0],
        [20.0, 20.0], zeros(2, 2), "stable",
    )
end