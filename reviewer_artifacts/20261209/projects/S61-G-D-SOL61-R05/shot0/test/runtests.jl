using Test
using PCSAFT

include("reference_cases.jl")

@testset "Frozen public references" begin
    for row in PUBLIC_ROWS
        id, _, _, T, P, _, _, rho, Z, A, H, S = row
        x, m, sigma, epsilon, mass, kij = reference_inputs(row)
        @testset "$id" begin
            state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test state.converged
            if state.converged
                # References are displayed rounded values from an external
                # implementation; the supplied legacy constants also differ.
                @test isapprox(state.rho_mol_m3, rho; rtol=3e-4, atol=0.03)
                @test isapprox(state.Z, Z; rtol=2e-4, atol=6e-5)
                @test isapprox(state.Ares_J_mol, A; rtol=3e-4, atol=0.05)
                @test isapprox(state.Hres_J_mol, H; rtol=4e-4, atol=0.2)
                @test isapprox(state.Sres_J_mol_K, S; rtol=5e-4, atol=0.001)
                pressure = evaluate_pressure(
                    T, state.rho_mol_m3, x, m, sigma, epsilon, kij,
                )
                @test pressure.converged
                @test isapprox(pressure.P_Pa, P; rtol=2e-9)
                @test isapprox(pressure.Ares_J_mol, state.Ares_J_mol; rtol=2e-10)
            end
        end
    end
end

@testset "Thermodynamic consistency and parameterization" begin
    T = 650.0
    rho = 400.0
    x = [0.3, 0.7]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    kij = [0.0 0.01; 0.01 0.0]
    R = PCSAFT.R

    fixed = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    @test fixed.converged
    @test fixed.P_Pa > 0
    state = evaluate_state(T, fixed.P_Pa, x, m, sigma, epsilon, mass, kij, "stable")
    @test state.converged
    if state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=2e-9)
        @test isapprox(
            fixed.P_Pa, state.Z * rho * R * T; rtol=2e-9,
        )
        @test isapprox(
            state.rho_mass_kg_m3, rho * sum(x .* mass) / 1000; rtol=2e-9,
        )
        @test isapprox(
            state.Gres_J_mol, R * T * sum(x .* state.lnphi); atol=1e-9,
        )
        @test isapprox(
            state.Hres_J_mol - T * state.Sres_PT_J_mol_K,
            state.Gres_J_mol; atol=1e-8,
        )
        @test isapprox(
            state.Sres_PT_J_mol_K,
            state.Sres_J_mol_K + R * log(state.Z); atol=1e-12,
        )

        dr = 0.05
        ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, kij).Ares_J_mol
        am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, kij).Ares_J_mol
        Z_fd = 1 + rho * (ap - am) / (2 * dr * R * T)
        @test isapprox(state.Z, Z_fd; rtol=2e-7, atol=3e-8)

        dt = 0.02
        apT = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol /
            (R * (T + dt))
        amT = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol /
            (R * (T - dt))
        derivative = (apT - amT) / (2 * dt)
        H_fd = R * T * (state.Z - 1 - T * derivative)
        @test isapprox(state.Hres_J_mol, H_fd; rtol=3e-7, atol=3e-5)

        # Perturb component mole amounts at fixed total volume.
        # d(N*a_res)/dn_k equals the reduced residual chemical potential.
        dn = 1e-5
        volume = 1 / rho
        for k in 1:2
            plus = copy(x)
            minus = copy(x)
            plus[k] += dn
            minus[k] -= dn
            np, nm = sum(plus), sum(minus)
            fp = np * evaluate_pressure(
                T, np / volume, plus ./ np, m, sigma, epsilon, kij,
            ).Ares_J_mol / (R * T)
            fm = nm * evaluate_pressure(
                T, nm / volume, minus ./ nm, m, sigma, epsilon, kij,
            ).Ares_J_mol / (R * T)
            mu_fd = (fp - fm) / (2 * dn)
            @test isapprox(
                state.lnphi[k] + log(state.Z), mu_fd;
                rtol=3e-7, atol=3e-8,
            )
        end

        permutation = [2, 1]
        reordered = evaluate_state(
            T, fixed.P_Pa, x[permutation], m[permutation], sigma[permutation],
            epsilon[permutation], mass[permutation], kij[permutation, permutation],
            "stable",
        )
        @test reordered.converged
        @test isapprox(reordered.rho_mol_m3, state.rho_mol_m3; rtol=2e-9)
        @test isapprox(reordered.Hres_J_mol, state.Hres_J_mol; rtol=2e-9)
        @test all(isapprox.(reordered.lnphi, state.lnphi[permutation]; atol=1e-9))
    end

    zero = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0
    dilute = evaluate_pressure(T, 1e-8, x, m, sigma, epsilon, kij)
    @test isapprox(dilute.Z, 1.0; atol=1e-10)
    @test abs(dilute.Ares_J_mol) < 1e-6
end

@testset "Bubble equilibrium and pure endpoint" begin
    T = 300.0
    x = [0.4, 0.6]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)

    bubble = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0
        @test all(>=(0), bubble.y_vapor)
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(T, bubble.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        vapor = evaluate_state(
            T, bubble.P_Pa, bubble.y_vapor, m, sigma, epsilon, mass, kij, "vapor",
        )
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            residual = log.(x) .+ liquid.lnphi .-
                log.(bubble.y_vapor) .- vapor.lnphi
            @test maximum(abs.(residual)) < 2e-7
            @test isapprox(
                liquid.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=2e-8,
            )
            @test isapprox(
                vapor.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=2e-8,
            )
        end
    end

    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        liquid = evaluate_state(
            T, endpoint.P_Pa, [1.0, 0.0], m, sigma, epsilon, mass, kij, "liquid",
        )
        vapor = evaluate_state(
            T, endpoint.P_Pa, [1.0, 0.0], m, sigma, epsilon, mass, kij, "vapor",
        )
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            @test abs(liquid.lnphi[1] - vapor.lnphi[1]) < 2e-7
        end
    end
end

@testset "Input and failure behavior" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    kij = zeros(1, 1)
    @test_throws ArgumentError evaluate_state(
        0.0, 1e5, [1.0], m, sigma, epsilon, mass, kij, "stable",
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], m, sigma, epsilon, mass, kij, "stable",
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5], m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], [0.0], sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], m, sigma, epsilon, ones(1, 1),
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], m, sigma, epsilon, mass, kij, "unknown",
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 1.0], [3.0, 3.0],
        [150.0, 150.0], [0.0 0.1; 0.2 0.0],
    )
    failed = evaluate_state(
        300.0, 1e18, [1.0], m, sigma, epsilon, mass, kij, "stable",
    )
    @test !failed.converged
    @test isnan(failed.rho_mol_m3)
    no_saturation = bubble_point(
        650.0, [1.0], m, sigma, epsilon, mass, kij,
    )
    @test !no_saturation.converged
end