using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

@testset "PCSAFT interface" begin
    T = 298.15
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mw = [16.043]
    kij = zeros(1, 1)

    dilute = evaluate_pressure(T, 1e-3, x, m, sigma, epsilon, kij)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; rtol=1e-5)

    fixed = evaluate_pressure(T, 400.0, x, m, sigma, epsilon, kij)
    @test fixed.converged
    state = evaluate_state(T, fixed.P_Pa, x, m, sigma, epsilon,
                           mw, kij, "vapor")
    @test state.converged
    @test isapprox(state.rho_mol_m3, 400.0; rtol=2e-7)
    @test length(state.lnphi) == 1
    @test all(isfinite, (
        state.Z, state.Ares_J_mol, state.Hres_J_mol,
        state.Sres_J_mol_K
    ))

    entropy_from_state = (state.Hres_J_mol - state.Ares_J_mol) / T -
                         PCSAFT.R * (state.Z - 1)
    @test isapprox(state.Sres_J_mol_K, entropy_from_state; rtol=2e-8)

    @test_throws ArgumentError evaluate_pressure(
        -1.0, 400.0, x, m, sigma, epsilon, kij
    )
    @test_throws DimensionMismatch evaluate_pressure(
        T, 400.0, [0.5, 0.5], m, sigma, epsilon, kij
    )
end