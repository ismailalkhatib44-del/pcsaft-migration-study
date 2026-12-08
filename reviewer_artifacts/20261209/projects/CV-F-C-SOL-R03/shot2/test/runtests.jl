using Test
using PCSAFT

@testset "PCSAFT smoke checks" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.043]
    x = [1.0]
    kij = zeros(1, 1)

    dilute = evaluate_pressure(
        298.15, 1.0, x, m, sigma, epsilon, kij
    )
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-3)

    state = evaluate_state(
        298.15, 1.0e6, x, m, sigma, epsilon, mass, kij, "stable"
    )
    @test state.converged
    @test state.rho_mol_m3 > 0.0
    @test state.Z > 0.0
    @test state.mass_density_kg_m3 > 0.0
    @test length(state.lnphi) == 1

    recovered = evaluate_pressure(
        298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij
    )
    @test recovered.converged
    @test isapprox(recovered.P_Pa, 1.0e6; rtol=1.0e-8)

    entropy_from_helmholtz =
        (state.Hres_J_mol - state.Ares_J_mol) / 298.15 -
        R * (state.Z - 1.0)
    @test isapprox(
        state.Sres_J_mol_K,
        entropy_from_helmholtz;
        rtol=1.0e-9,
        atol=1.0e-9
    )
end