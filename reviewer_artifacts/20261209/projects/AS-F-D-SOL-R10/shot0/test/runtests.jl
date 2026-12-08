using Test

include("../src/PCSAFT.jl")
using .PCSAFT

@testset "PC-SAFT fixed-density and state consistency" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    kij = zeros(1, 1)

    dilute = evaluate_pressure(
        298.15, 1.0e-3, [1.0], m, sigma, epsilon, kij
    )
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol = 1.0e-6)

    state = evaluate_state(
        298.15, 1.0e6, [1.0], m, sigma, epsilon,
        [16.0425], kij, "stable"
    )
    @test state.converged
    @test isapprox(state.rho_mol_m3, 411.07; rtol = 0.01)
    @test isapprox(state.Z, 0.9813; rtol = 0.01)
    @test isapprox(state.Ares_J_mol, -46.8815; rtol = 0.02)
    @test isapprox(state.Hres_J_mol, -163.74; rtol = 0.02)
    @test isapprox(state.Sres_J_mol_K, -0.2367; rtol = 0.03)

    roundtrip = evaluate_pressure(
        298.15, state.rho_mol_m3, [1.0], m, sigma, epsilon, kij
    )
    @test roundtrip.converged
    @test isapprox(roundtrip.P_Pa, 1.0e6; rtol = 1.0e-7)
end

@testset "Binary mixture public-state check" begin
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 2.0e6, x, m, sigma, epsilon,
        masses, kij, "stable"
    )
    @test state.converged
    @test isapprox(state.rho_mol_m3, 822.09; rtol = 0.02)
    @test isapprox(state.Z, 0.9814; rtol = 0.02)
    @test all(isfinite, state.lnphi)
end

@testset "Input validation" begin
    @test_throws ArgumentError evaluate_pressure(
        -1.0, 1.0, [1.0], [1.0], [3.0], [100.0], zeros(1, 1)
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [0.5, -0.5], [1.0, 1.0],
        [3.0, 3.0], [100.0, 100.0], [20.0, 20.0],
        zeros(2, 2), "stable"
    )
end