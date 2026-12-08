using Test
using PCSAFTScientific

@testset "PC-SAFT interfaces" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mw = [16.0425]
    kij = zeros(1, 1)

    dilute = evaluate_pressure(
        300.0, 1.0e-6, [1.0], m, sigma, epsilon, kij
    )
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-7)

    state = evaluate_state(
        298.15, 1.0e6, [1.0], m, sigma, epsilon,
        mw, kij, "stable"
    )
    @test state.converged
    @test state.rho_mol_m3 > 0.0
    @test state.Z > 0.0
    @test length(state.phi) == 1
    @test all(isfinite, (
        state.Ares_J_mol,
        state.Hres_J_mol,
        state.Sres_J_mol_K
    ))

    roundtrip = evaluate_pressure(
        298.15, state.rho_mol_m3, [1.0],
        m, sigma, epsilon, kij
    )
    @test roundtrip.converged
    @test isapprox(roundtrip.P_Pa, 1.0e6; rtol=2.0e-7)

    @test_throws ArgumentError evaluate_pressure(
        -1.0, 10.0, [1.0], m, sigma, epsilon, kij
    )
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 10.0, [0.5, 0.5], m, sigma, epsilon, kij
    )
end