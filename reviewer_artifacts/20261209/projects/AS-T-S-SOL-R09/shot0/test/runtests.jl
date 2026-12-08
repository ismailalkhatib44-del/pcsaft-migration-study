using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

@testset "PCSAFT smoke checks" begin
    x = [1.0]
    m = [1.2414]
    sigma = [3.2992]
    epsilon = [89.223]
    mass = [28.0134]
    kij = zeros(1, 1)

    dilute = evaluate_pressure(298.15, 1.0e-3, x, m, sigma, epsilon, kij)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-5)

    state = evaluate_state(
        298.15, 1.0e6, x, m, sigma, epsilon, mass, kij, "stable"
    )
    @test state.converged
    @test state.rho_mol_m3 > 0.0
    @test state.Z > 0.0

    check = evaluate_pressure(
        298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij
    )
    @test check.converged
    @test isapprox(check.P_Pa, 1.0e6; rtol=1.0e-8)
end