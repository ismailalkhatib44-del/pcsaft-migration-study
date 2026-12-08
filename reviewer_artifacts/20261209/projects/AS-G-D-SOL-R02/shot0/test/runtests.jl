using Test
using PCSAFT

@testset "PC-SAFT basic consistency" begin
    T = 298.15
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mm = [16.0425]
    kij = zeros(1, 1)

    fixed = evaluate_pressure(T, 411.07, x, m, sigma, epsilon, kij)
    @test fixed.converged
    @test isfinite(fixed.P_Pa)
    @test abs(fixed.P_Pa - 1.0e6) / 1.0e6 < 0.02
    @test fixed.Z > 0.0

    state = evaluate_state(
        T, 1.0e6, x, m, sigma, epsilon, mm, kij, "stable"
    )
    @test state.converged
    @test abs(state.rho_mol_m3 - 411.07) / 411.07 < 0.02
    @test isapprox(
        1.0e6,
        state.rho_mol_m3 * PCSAFT.R * T * state.Z;
        rtol=2.0e-8
    )
    @test length(state.lnphi) == 1
    @test state.phi[1] > 0.0
    @test state.Ares_J_mol < 0.0
    @test state.Hres_J_mol < 0.0
    @test state.Sres_J_mol_K < 0.0
end

@testset "Mixture validation and order symmetry" begin
    T = 298.15
    rho = 3400.0
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    kij = [0.0 0.03; 0.03 0.0]

    a = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    b = evaluate_pressure(
        T, rho, reverse(x), reverse(m), reverse(sigma),
        reverse(epsilon), reverse(reverse(kij, dims=1), dims=2)
    )

    @test a.converged
    @test b.converged
    @test isapprox(a.P_Pa, b.P_Pa; rtol=2.0e-12)
    @test isapprox(a.Ares_J_mol, b.Ares_J_mol; rtol=2.0e-12)

    @test_throws DimensionMismatch evaluate_pressure(
        T, rho, x, [1.0], sigma, epsilon, kij
    )
    @test_throws ArgumentError evaluate_pressure(
        T, rho, x, m, sigma, epsilon, [0.0 0.02; 0.03 0.0]
    )
end