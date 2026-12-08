using Test
using TitanPCSAFT

@testset "TitanPCSAFT" begin
    m = [1.2414]
    sigma = [3.2992]
    epsilon = [89.223]
    mw = [28.0134]
    x = [1.0]
    kij = zeros(1, 1)

    dilute = evaluate_pressure(300.0, 1.0e-3, x, m, sigma, epsilon, kij)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; rtol=1.0e-5)

    state = evaluate_state(
        298.15, 1.0e6, x, m, sigma, epsilon, mw, kij, "stable"
    )
    @test state.converged
    @test state.rho_mol_m3 > 0.0
    @test state.rho_kg_m3 > 0.0
    @test length(state.phi) == 1
    @test state.phi[1] > 0.0

    roundtrip = evaluate_pressure(
        298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij
    )
    @test roundtrip.converged
    @test isapprox(roundtrip.P_Pa, 1.0e6; rtol=1.0e-8)
    @test isapprox(roundtrip.Z, state.Z; rtol=1.0e-10)
end