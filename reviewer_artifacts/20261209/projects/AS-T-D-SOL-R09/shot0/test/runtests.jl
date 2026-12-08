using Test
using PCSAFT

const R = 8.31446261815324

@testset "PC-SAFT public state and identities" begin
    T = 298.15
    P = 1.0e6
    x = [1.0]
    m = [1.2414]
    sigma = [3.2992]
    epsilon = [89.223]
    molar_mass = [28.0134]
    kij = zeros(1, 1)

    state = evaluate_state(
        T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
    )

    @test state.converged
    @test isapprox(state.rho_mol_m3, 404.64; rtol=5.0e-3)
    @test isapprox(state.Z, 0.9969; atol=5.0e-4)
    @test isapprox(state.Ares_J_mol, -7.9182; rtol=2.0e-2)
    @test isapprox(state.Hres_J_mol, -68.22; rtol=2.0e-2)
    @test isapprox(state.Sres_J_mol_K, -0.1768; rtol=3.0e-2)
    @test isapprox(
        P,
        state.Z * state.rho_mol_m3 * R * T;
        rtol=2.0e-8,
    )

    fixed = evaluate_pressure(
        T, state.rho_mol_m3, x, m, sigma, epsilon, kij
    )
    @test fixed.converged
    @test isapprox(fixed.P_Pa, P; rtol=2.0e-8)
    @test isapprox(fixed.Z, state.Z; rtol=2.0e-10)
    @test isapprox(fixed.Ares_J_mol, state.Ares_J_mol; rtol=2.0e-10)

    zero = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0
end

@testset "Mixture validation and pressure" begin
    T = 298.15
    rho = 1000.0
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    kij = [0.0 0.03; 0.03 0.0]

    result = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    @test result.converged
    @test isfinite(result.P_Pa)
    @test result.P_Pa > 0.0

    @test_throws ArgumentError evaluate_pressure(
        T, rho, [0.4, 0.4], m, sigma, epsilon, kij
    )
    @test_throws ArgumentError evaluate_pressure(
        -1.0, rho, x, m, sigma, epsilon, kij
    )
    @test_throws ArgumentError evaluate_pressure(
        T, rho, x, m, sigma, epsilon, [0.0 0.02; 0.03 0.0]
    )
end