using Test
using FrozenPCSAFT

include("fixtures.jl")

const GAS_CONSTANT = FrozenPCSAFT.R

function state(T, P, x, parameters, phase="stable")
    return evaluate_state(T, P, x, parameters.m, parameters.sigma,
        parameters.epsilon, parameters.mass, parameters.kij, phase)
end

function pressure(T, rho, x, parameters)
    return evaluate_pressure(T, rho, x, parameters.m, parameters.sigma,
        parameters.epsilon, parameters.kij)
end

@testset "Public reference states" begin
    for row in PUBLIC_CASES
        id, group, T, P, x1, rho_ref, Z_ref, A_ref, H_ref, S_ref = row
        parameters = PUBLIC_PARAMETERS[group]
        x = length(parameters.m) == 1 ? [1.0] : [x1, 1.0 - x1]
        @testset "$id" begin
            result = state(T, P, x, parameters)
            @test result.converged
            if result.converged
                # The reference values are displayed with limited precision.
                # The mandated modern R and exact Avogadro constant also
                # differ slightly from the legacy implementation.
                @test isapprox(result.rho_mol_m3, rho_ref; rtol=6.0e-4)
                @test isapprox(result.Z, Z_ref; rtol=3.0e-4, atol=6.0e-5)
                @test isapprox(result.Ares_J_mol, A_ref; rtol=1.0e-3, atol=0.02)
                @test isapprox(result.Hres_J_mol, H_ref; rtol=1.0e-3, atol=0.08)
                @test isapprox(result.Sres_J_mol_K, S_ref;
                    rtol=3.0e-3, atol=0.004)
                direct = pressure(T, result.rho_mol_m3, x, parameters)
                @test direct.converged
                @test isapprox(direct.P_Pa, P; rtol=5.0e-8)
                @test isapprox(direct.Z, result.Z; rtol=2.0e-12)
                @test isapprox(direct.Ares_J_mol, result.Ares_J_mol;
                    rtol=2.0e-12, atol=1.0e-10)
            end
        end
    end
end

@testset "Independent derivative checks and identities" begin
    parameters = PUBLIC_PARAMETERS[5]
    T = 298.15
    P = 8.0e6
    x = [0.4, 0.6]
    result = state(T, P, x, parameters)
    @test result.converged
    if result.converged
        rho = result.rho_mol_m3
        step_rho = rho * 2.0e-5
        minus = pressure(T, rho - step_rho, x, parameters)
        plus = pressure(T, rho + step_rho, x, parameters)
        a_minus = minus.Ares_J_mol / (GAS_CONSTANT * T)
        a_plus = plus.Ares_J_mol / (GAS_CONSTANT * T)
        Z_finite_difference = 1.0 + rho * (a_plus - a_minus) / (2.0 * step_rho)
        @test isapprox(result.Z, Z_finite_difference; rtol=2.0e-7)

        step_T = T * 1.0e-5
        lower_T = pressure(T - step_T, rho, x, parameters)
        upper_T = pressure(T + step_T, rho, x, parameters)
        lower_a = lower_T.Ares_J_mol / (GAS_CONSTANT * (T - step_T))
        upper_a = upper_T.Ares_J_mol / (GAS_CONSTANT * (T + step_T))
        a_T = (upper_a - lower_a) / (2.0 * step_T)
        H_finite_difference = GAS_CONSTANT * T *
            (-T * a_T + result.Z - 1.0)
        @test isapprox(result.Hres_J_mol, H_finite_difference; rtol=2.0e-6)

        @test isapprox(result.Sres_P_J_mol_K,
            result.Sres_J_mol_K + GAS_CONSTANT * log(result.Z);
            rtol=2.0e-12, atol=1.0e-12)
        @test isapprox(result.Gres_J_mol,
            result.Hres_J_mol - T * result.Sres_P_J_mol_K;
            rtol=2.0e-12, atol=1.0e-9)
        @test isapprox(sum(x .* result.lnphi),
            result.Gres_J_mol / (GAS_CONSTANT * T);
            rtol=2.0e-12, atol=1.0e-12)
        expected_mass = rho * sum(x .* parameters.mass) * 1.0e-3
        @test isapprox(result.rho_mass_kg_m3, expected_mass; rtol=2.0e-12)
    end
end

@testset "Permutation, dilute limit, and inactive component" begin
    parameters = PUBLIC_PARAMETERS[5]
    x = [0.25, 0.75]
    original = state(298.15, 8.0e6, x, parameters)
    permutation = [2, 1]
    swapped = (m=parameters.m[permutation],
        sigma=parameters.sigma[permutation],
        epsilon=parameters.epsilon[permutation],
        mass=parameters.mass[permutation],
        kij=parameters.kij[permutation, permutation])
    reordered = state(298.15, 8.0e6, x[permutation], swapped)
    @test original.converged && reordered.converged
    if original.converged && reordered.converged
        @test isapprox(original.rho_mol_m3, reordered.rho_mol_m3; rtol=1.0e-9)
        @test isapprox(original.Hres_J_mol, reordered.Hres_J_mol; rtol=1.0e-9)
        @test isapprox(original.lnphi, reordered.lnphi[permutation]; rtol=1.0e-9)
    end

    zero_density = pressure(300.0, 0.0, [0.5, 0.5], parameters)
    @test zero_density.converged
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0

    dilute = state(300.0, 0.1, [0.5, 0.5], parameters, "vapor")
    @test dilute.converged
    if dilute.converged
        @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
        @test maximum(abs.(dilute.lnphi)) < 1.0e-7
        @test isapprox(dilute.rho_mol_m3, 0.1 / (GAS_CONSTANT * 300.0);
            rtol=1.0e-7)
    end

    pure = state(298.15, 1.0e6, [1.0], PUBLIC_PARAMETERS[2])
    binary = state(298.15, 1.0e6, [0.0, 1.0], parameters)
    @test pure.converged && binary.converged
    if pure.converged && binary.converged
        @test isapprox(pure.rho_mol_m3, binary.rho_mol_m3; rtol=1.0e-9)
        @test isapprox(pure.lnphi[1], binary.lnphi[2]; rtol=1.0e-9)
    end
end

@testset "Phase branches and bubble consistency" begin
    parameters = PUBLIC_PARAMETERS[7]
    T = 330.0
    x = [0.35, 0.65]
    bubble = bubble_point(T, x, parameters.m, parameters.sigma,
        parameters.epsilon, parameters.mass, parameters.kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test all(value -> value >= 0.0, bubble.y_vapor)
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=2.0e-15)
        liquid = state(T, bubble.P_Pa, x, parameters, "liquid")
        vapor = state(T, bubble.P_Pa, bubble.y_vapor, parameters, "vapor")
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            residual = log.(x) .+ liquid.lnphi .-
                log.(bubble.y_vapor) .- vapor.lnphi
            @test maximum(abs.(residual)) < 2.0e-6
            @test liquid.packing_fraction > vapor.packing_fraction
            @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3;
                rtol=1.0e-8)
            @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3;
                rtol=1.0e-8)
        end
    end

    endpoint_parameters = PUBLIC_PARAMETERS[6]
    endpoint = bubble_point(150.0, [1.0, 0.0],
        endpoint_parameters.m, endpoint_parameters.sigma,
        endpoint_parameters.epsilon, endpoint_parameters.mass,
        endpoint_parameters.kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        liquid = state(150.0, endpoint.P_Pa, [1.0, 0.0],
            endpoint_parameters, "liquid")
        vapor = state(150.0, endpoint.P_Pa, [1.0, 0.0],
            endpoint_parameters, "vapor")
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            @test liquid.rho_mol_m3 > vapor.rho_mol_m3
            @test abs(liquid.lnphi[1] - vapor.lnphi[1]) < 2.0e-6
            stable = state(150.0, endpoint.P_Pa, [1.0, 0.0],
                endpoint_parameters, "stable")
            @test stable.converged
            if stable.converged
                @test stable.Gres_J_mol <=
                    min(liquid.Gres_J_mol, vapor.Gres_J_mol) + 1.0e-5
            end
        end
    end

    above_critical = bubble_point(400.0, [1.0, 0.0],
        endpoint_parameters.m, endpoint_parameters.sigma,
        endpoint_parameters.epsilon, endpoint_parameters.mass,
        endpoint_parameters.kij)
    @test !above_critical.converged
end

@testset "Input validation" begin
    parameters = PUBLIC_PARAMETERS[5]
    @test_throws ArgumentError state(0.0, 1.0e6, [0.5, 0.5], parameters)
    @test_throws ArgumentError state(300.0, 0.0, [0.5, 0.5], parameters)
    @test_throws ArgumentError state(300.0, 1.0e6, [0.4, 0.4], parameters)
    @test_throws ArgumentError state(300.0, 1.0e6, [-0.1, 1.1], parameters)
    @test_throws ArgumentError state(300.0, 1.0e6, [1.0], parameters)
    @test_throws ArgumentError state(300.0, 1.0e6, [0.5, 0.5],
        parameters, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [0.5, 0.5],
        parameters.m, parameters.sigma, parameters.epsilon, parameters.kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
        parameters.m, parameters.sigma, parameters.epsilon,
        [0.0 0.03; 0.02 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
        parameters.m, parameters.sigma, parameters.epsilon,
        [0.1 0.03; 0.03 0.0])
    @test_throws DomainError pressure(300.0, 1.0e8, [0.5, 0.5], parameters)
    pure_parameters = PUBLIC_PARAMETERS[1]
    @test_throws ArgumentError bubble_point(300.0, [1.0],
        pure_parameters.m, pure_parameters.sigma, pure_parameters.epsilon,
        pure_parameters.mass, pure_parameters.kij)
end