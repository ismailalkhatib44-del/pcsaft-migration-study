using Test
using PCSAFT

@testset "PC-SAFT smoke tests" begin
    T = 298.15
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    kij = zeros(1, 1)

    fixed = evaluate_pressure(T, 411.0, x, m, sigma, epsilon, kij)
    @test fixed.converged
    @test fixed.P_Pa > 0.0
    @test isfinite(fixed.Ares_J_mol)

    state = evaluate_state(
        T, fixed.P_Pa, x, m, sigma, epsilon, mass, kij, "vapor"
    )
    @test state.converged
    @test isapprox(state.rho_mol_m3, 411.0; rtol=1e-6)
    @test length(state.lnphi) == 1
    @test state.mass_density_kg_m3 > 0.0

    # At fixed volume, Hres = Ares + T*Sres + R*T*(Z-1).
    @test isapprox(
        state.Hres_J_mol,
        state.Ares_J_mol + T * state.Sres_J_mol_K +
        R_GAS * T * (state.Z - 1.0);
        rtol=2e-7,
        atol=2e-5
    )

    mix = evaluate_pressure(
        298.15, 1000.0, [0.5, 0.5],
        [1.2414, 1.0], [3.2992, 3.7039], [89.223, 150.03],
        [0.0 0.03; 0.03 0.0]
    )
    @test mix.converged
    @test mix.Z > 0.0

    @test_throws ArgumentError evaluate_pressure(
        -1.0, 1000.0, x, m, sigma, epsilon, kij
    )
    @test_throws ArgumentError evaluate_pressure(
        T, 1000.0, [0.4], m, sigma, epsilon, kij
    )
end