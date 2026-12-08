using Test
using PCSAFTScientific

@testset "PC-SAFT interfaces" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mw = [16.0425]
    kij = zeros(1, 1)

    dilute = evaluate_pressure(
        300.0, 1.0e-6, [1.0],
        m, sigma, epsilon, kij
    )
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-7)

    state = evaluate_state(
        298.15, 1.0e6, [1.0],
        m, sigma, epsilon, mw, kij, "stable"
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
    @test isapprox(
        roundtrip.P_Pa, 1.0e6; rtol=2.0e-7
    )

    @test_throws ArgumentError evaluate_pressure(
        -1.0, 10.0, [1.0],
        m, sigma, epsilon, kij
    )
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 10.0, [0.5, 0.5],
        m, sigma, epsilon, kij
    )
end

@testset "near-critical bubble continuation" begin
    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mw = [16.0425, 44.0956]
    kij = zeros(2, 2)

    bubble = bubble_point(
        230.0, [0.65, 0.35],
        m, sigma, epsilon, mw, kij
    )

    @test bubble.converged
    @test isapprox(
        bubble.P_Pa,
        6_287_002.442730186;
        rtol=0.005
    )
    @test isapprox(
        bubble.y_vapor[1],
        0.9527438055981285;
        atol=0.001
    )
    @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-12)
    @test bubble.rho_liquid_mol_m3 >
          bubble.rho_vapor_mol_m3 > 0.0
end