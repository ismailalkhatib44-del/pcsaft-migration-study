using Test
using TitanPCSAFT

const PARAMETERS = (
    (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770),
)

@testset "Supplied public states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        columns = split(line, ',')
        identifier = columns[1]
        T = parse(Float64, columns[2])
        P = parse(Float64, columns[3])
        first = parse(Int, columns[4])
        second = parse(Int, columns[5])
        x1 = parse(Float64, columns[6])
        ids = second == 0 ? [first] : [first, second]
        x = second == 0 ? [1.0] : [x1, 1.0 - x1]
        m = [PARAMETERS[i].m for i in ids]
        sigma = [PARAMETERS[i].sigma for i in ids]
        epsilon = [PARAMETERS[i].epsilon for i in ids]
        mass = [PARAMETERS[i].mass for i in ids]
        kij = zeros(length(ids), length(ids))
        if ids == [1, 2]
            kij[1, 2] = kij[2, 1] = 0.03
        end
        expected = parse.(Float64, columns[7:11])
        @testset "$identifier" begin
            result = evaluate_state(T, P, x, m, sigma, epsilon,
                                    mass, kij, "stable")
            @test result.converged
            @test isapprox(result.rho_mol_m3, expected[1]; rtol=5e-4, atol=0.1)
            @test isapprox(result.Z, expected[2]; rtol=5e-4, atol=2e-4)
            @test isapprox(result.Ares_J_mol, expected[3]; rtol=4e-3, atol=0.3)
            @test isapprox(result.Hres_J_mol, expected[4]; rtol=4e-3, atol=1.0)
            @test isapprox(result.Sres_J_mol_K, expected[5];
                           rtol=8e-3, atol=0.003)
            fixed = evaluate_pressure(T, result.rho_mol_m3,
                                      x, m, sigma, epsilon, kij)
            @test fixed.converged
            @test isapprox(fixed.P_Pa, P; rtol=2e-8, atol=1e-5)
        end
    end
end

@testset "Thermodynamic identities and permutation" begin
    T = 298.15
    density = 1800.0
    x = [0.3, 0.7]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    h = 1.0e-5

    base = evaluate_pressure(T, density, x, m, sigma, epsilon, kij)
    minus = evaluate_pressure(T, density * (1 - h),
                              x, m, sigma, epsilon, kij)
    plus = evaluate_pressure(T, density * (1 + h),
                             x, m, sigma, epsilon, kij)
    derivative = (plus.Ares_J_mol - minus.Ares_J_mol) /
                 (2h * density * R * T)
    @test isapprox(base.Z, 1 + density * derivative; rtol=2e-7)

    state = evaluate_state(T, base.P_Pa, x, m, sigma, epsilon,
                           mass, kij, "stable")
    @test state.converged
    @test isapprox(state.rho_mol_m3, density; rtol=2e-8)
    cold = evaluate_pressure(T * (1 - h), density,
                             x, m, sigma, epsilon, kij)
    hot = evaluate_pressure(T * (1 + h), density,
                            x, m, sigma, epsilon, kij)
    da_dT = (hot.Ares_J_mol / (R * T * (1 + h)) -
             cold.Ares_J_mol / (R * T * (1 - h))) / (2h * T)
    expected_h = R * T * (-T * da_dT + state.Z - 1)
    @test isapprox(state.Hres_J_mol, expected_h; rtol=2e-7, atol=1e-5)
    @test isapprox(state.Hres_J_mol - T * state.Sres_J_mol_K,
                   state.Ares_J_mol + R * T * (state.Z - 1); atol=1e-9)
    @test isapprox(state.Hres_J_mol - T * state.Sres_PT_J_mol_K,
                   state.Gres_J_mol; atol=1e-9)
    @test isapprox(sum(x .* state.lnphi), state.Gres_J_mol / (R * T);
                   atol=1e-11)

    permutation = [2, 1]
    permuted = evaluate_state(T, base.P_Pa, x[permutation], m[permutation],
                              sigma[permutation], epsilon[permutation],
                              mass[permutation], kij[permutation, permutation],
                              "stable")
    @test isapprox(state.rho_mol_m3, permuted.rho_mol_m3; rtol=1e-11)
    @test isapprox(state.Hres_J_mol, permuted.Hres_J_mol; rtol=1e-11)
    @test isapprox(state.lnphi, permuted.lnphi[permutation]; rtol=1e-10)

    ideal = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test ideal.converged
    @test ideal.P_Pa == 0.0
    @test ideal.Z == 1.0
    @test ideal.Ares_J_mol == 0.0
end

@testset "Binary and endpoint coexistence" begin
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    for x in ([0.2, 0.8], [0.0, 1.0])
        bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
        @test bubble.converged
        if bubble.converged
            @test bubble.P_Pa > 0
            @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
            @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
            liquid = evaluate_state(110.0, bubble.P_Pa, x, m, sigma,
                                    epsilon, mass, kij, "liquid")
            vapor = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                                   m, sigma, epsilon, mass, kij, "vapor")
            @test liquid.converged && vapor.converged
            @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3;
                           rtol=2e-6)
            @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3;
                           rtol=2e-6)
            for i in 1:2
                if x[i] > 0
                    residual = log(x[i]) + liquid.lnphi[i] -
                               log(bubble.y_vapor[i]) - vapor.lnphi[i]
                    @test abs(residual) < 2e-6
                else
                    @test bubble.y_vapor[i] == 0.0
                end
            end
        end
    end
end

@testset "Input errors" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.030]
    k = zeros(1, 1)
    @test_throws DomainError evaluate_pressure(0.0, 100.0,
                                               [1.0], m, sigma, epsilon, k)
    @test_throws DomainError evaluate_pressure(300.0, -1.0,
                                               [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0,
                                                  [0.8], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0,
                                                  [1.0], [1.0, 2.0],
                                                  sigma, epsilon, k)
    @test_throws DomainError evaluate_state(300.0, 0.0, [1.0], m, sigma,
                                             epsilon, [16.0425], k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, sigma,
                                                epsilon, [16.0425], k, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 1.2], [3.7, 3.3],
        [150.0, 89.0], [0.0 0.03; 0.01 0.0])
end