using Test
using TitanPCSAFT

include("public_reference.jl")

@testset "Frozen public states" begin
    for (id, T, P, names, x1, interaction, expected) in PUBLIC_ROWS
        @testset "$id" begin
            x, m, sigma, epsilon, masses, kij =
                reference_parameters(names, x1, interaction)
            state = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
            @test state.converged
            if state.converged
                density, Z, A, H, S = expected
                # Public rows contain rounded displays from another implementation.
                @test isapprox(state.rho_mol_m3, density; rtol = 5.0e-4, atol = 0.02)
                @test isapprox(state.Z, Z; rtol = 0.0, atol = 1.5e-4)
                @test isapprox(state.Ares_J_mol, A; rtol = 3.0e-3, atol = 0.2)
                @test isapprox(state.Hres_J_mol, H; rtol = 3.0e-3, atol = 0.5)
                @test isapprox(state.Sres_J_mol_K, S; rtol = 5.0e-3, atol = 0.003)

                pressure = evaluate_pressure(
                    T, state.rho_mol_m3, x, m, sigma, epsilon, kij,
                )
                @test pressure.converged
                @test isapprox(pressure.P_Pa, P; rtol = 1.0e-7, atol = 1.0e-6)
                @test isapprox(pressure.Ares_J_mol, state.Ares_J_mol;
                    rtol = 1.0e-11, atol = 1.0e-8)

                @test isapprox(
                    state.Hres_J_mol - T * state.Sres_J_mol_K,
                    state.Ares_J_mol + R * T * (state.Z - 1.0);
                    rtol = 1.0e-11, atol = 1.0e-8,
                )
                @test isapprox(
                    state.Hres_J_mol - T * state.Sres_PT_J_mol_K,
                    state.Ares_J_mol + R * T * (state.Z - 1.0 - log(state.Z));
                    rtol = 1.0e-11, atol = 1.0e-8,
                )
                @test isapprox(
                    sum(x .* state.lnphi),
                    state.Ares_J_mol / (R * T) + state.Z - 1.0 - log(state.Z);
                    rtol = 1.0e-10, atol = 1.0e-10,
                )
            end
        end
    end
end

@testset "Independent thermodynamic derivatives" begin
    x, m, sigma, epsilon, masses, kij =
        reference_parameters(("N2", "CH4"), 0.37, 0.030)
    T = 298.15
    P = 4.0e6
    state = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
    @test state.converged
    if state.converged
        rho = state.rho_mol_m3
        h = 1.0e-4
        low = evaluate_pressure(T, rho * (1.0 - h), x, m, sigma, epsilon, kij)
        high = evaluate_pressure(T, rho * (1.0 + h), x, m, sigma, epsilon, kij)
        rho_a_rho = (high.Ares_J_mol - low.Ares_J_mol) / (2.0 * h * R * T)
        @test isapprox(rho_a_rho, state.Z - 1.0; rtol = 2.0e-6, atol = 1.0e-8)

        lowT = evaluate_pressure(T * (1.0 - h), rho, x, m, sigma, epsilon, kij)
        highT = evaluate_pressure(T * (1.0 + h), rho, x, m, sigma, epsilon, kij)
        A_T = (highT.Ares_J_mol - lowT.Ares_J_mol) / (2.0 * h * T)
        H_from_A = state.Ares_J_mol - T * A_T + R * T * (state.Z - 1.0)
        @test isapprox(H_from_A, state.Hres_J_mol; rtol = 3.0e-6, atol = 1.0e-4)

        dx = 1.0e-5
        xp = [x[1] + dx, x[2] - dx]
        xm = [x[1] - dx, x[2] + dx]
        pp = evaluate_pressure(T, rho, xp, m, sigma, epsilon, kij)
        pm = evaluate_pressure(T, rho, xm, m, sigma, epsilon, kij)
        simplex_derivative = (pp.Ares_J_mol - pm.Ares_J_mol) / (2.0 * dx * R * T)
        @test isapprox(
            simplex_derivative, state.mu_res_RT[1] - state.mu_res_RT[2];
            rtol = 3.0e-6, atol = 1.0e-7,
        )
    end
end

@testset "Limits, ordering, and validation" begin
    x, m, sigma, epsilon, masses, kij =
        reference_parameters(("N2", "CH4"), 0.2, 0.030)
    zero = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0

    dilute = evaluate_state(
        300.0, 0.01, x, m, sigma, epsilon, masses, kij, "vapor",
    )
    @test dilute.converged
    if dilute.converged
        @test isapprox(dilute.Z, 1.0; atol = 1.0e-8)
        @test maximum(abs.(dilute.lnphi)) < 1.0e-8
        @test isapprox(dilute.rho_mol_m3, 0.01 / (R * 300.0); rtol = 1.0e-8)
    end

    a = evaluate_state(298.15, 8.0e6, x, m, sigma, epsilon, masses, kij, "stable")
    order = [2, 1]
    b = evaluate_state(
        298.15, 8.0e6, x[order], m[order], sigma[order], epsilon[order],
        masses[order], kij[order, order], "stable",
    )
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol = 1.0e-9)
        @test isapprox(a.Ares_J_mol, b.Ares_J_mol; rtol = 1.0e-9)
        @test all(isapprox.(a.lnphi[order], b.lnphi; rtol = 1.0e-9, atol = 1.0e-10))
        @test isapprox(
            a.rho_mass_kg_m3,
            a.rho_mol_m3 * sum(x .* masses) * 1.0e-3;
            rtol = 1.0e-12,
        )
    end

    full = evaluate_pressure(250.0, 1000.0, [0.0, 1.0], m, sigma, epsilon, kij)
    pure = evaluate_pressure(
        250.0, 1000.0, [1.0], [m[2]], [sigma[2]], [epsilon[2]], zeros(1, 1),
    )
    @test full.converged && pure.converged
    @test isapprox(full.P_Pa, pure.P_Pa; rtol = 1.0e-12)
    @test isapprox(full.Ares_J_mol, pure.Ares_J_mol; rtol = 1.0e-12)

    @test_throws ArgumentError evaluate_pressure(
        0.0, 1000.0, x, m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, x, m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, [0.2, 0.7], m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, [-0.1, 1.1], m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, x, [1.0], sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, x, m, sigma, epsilon, [0.0 0.03; 0.02 0.0],
    )
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, x, m, sigma, epsilon, masses, kij, "stable",
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, x, m, sigma, epsilon, masses, kij, "unknown",
    )
end

@testset "Titan branches and bubble equilibrium" begin
    x, m, sigma, epsilon, masses, kij =
        reference_parameters(("N2", "CH4"), 0.2, 0.030)
    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "vapor")
    @test liquid.converged && vapor.converged
    if liquid.converged && vapor.converged
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    end

    xb = [0.1, 0.9]
    bubble = bubble_point(110.0, xb, m, sigma, epsilon, masses, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol = 1.0e-12)
        @test all(v -> 0.0 <= v <= 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(
            110.0, bubble.P_Pa, xb, m, sigma, epsilon, masses, kij, "liquid",
        )
        v = evaluate_state(
            110.0, bubble.P_Pa, bubble.y_vapor,
            m, sigma, epsilon, masses, kij, "vapor",
        )
        @test l.converged && v.converged
        if l.converged && v.converged
            residual = log.(xb) .+ l.lnphi .-
                       log.(bubble.y_vapor) .- v.lnphi
            @test maximum(abs.(residual)) <= 2.0e-8
        end
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, masses, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        l = evaluate_state(
            110.0, endpoint.P_Pa, [0.0, 1.0],
            m, sigma, epsilon, masses, kij, "liquid",
        )
        v = evaluate_state(
            110.0, endpoint.P_Pa, [0.0, 1.0],
            m, sigma, epsilon, masses, kij, "vapor",
        )
        @test l.converged && v.converged
        if l.converged && v.converged
            @test abs(l.lnphi[2] - v.lnphi[2]) <= 2.0e-8
        end
    end
end