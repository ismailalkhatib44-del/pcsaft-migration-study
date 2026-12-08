using Test

include(joinpath(@__DIR__, "..", "src", "TitanPCSAFT.jl"))
using .TitanPCSAFT
include(joinpath(@__DIR__, "fixtures.jl"))

const R = TitanPCSAFT.R_GAS

@testset "Supplied public reference states" begin
    for row in PUBLIC_ROWS
        id, i1, i2, T, P, x1, interaction,
            expected_rho, expected_Z, expected_A, expected_H,
            expected_S, expected_mass = row
        ids = i2 == 0 ? [i1] : [i1, i2]
        components = [PUBLIC_COMPONENTS[i] for i in ids]
        masses = [c[1] for c in components]
        m = [c[2] for c in components]
        sigma = [c[3] for c in components]
        energy = [c[4] for c in components]
        x = i2 == 0 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(length(ids), length(ids))
        if length(ids) == 2
            kij[1, 2] = interaction
            kij[2, 1] = interaction
        end
        @testset "$id" begin
            state = evaluate_state(T, P, x, m, sigma, energy, masses, kij, "stable")
            @test state.converged
            if state.converged
                @test isapprox(state.rho_mol_m3, expected_rho; atol=0.05, rtol=3e-4)
                @test isapprox(state.rho_kg_m3, expected_mass; atol=0.02, rtol=3e-4)
                @test isapprox(state.Z, expected_Z; atol=1.5e-4, rtol=0.0)
                @test isapprox(state.Ares_J_mol, expected_A; atol=0.2, rtol=3e-4)
                @test isapprox(state.Hres_J_mol, expected_H; atol=0.5, rtol=5e-4)
                @test isapprox(state.Sres_J_mol_K, expected_S; atol=0.003, rtol=5e-4)
                pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, energy, kij)
                @test pressure.converged
                @test isapprox(pressure.P_Pa, P; rtol=1e-8, atol=1e-3)
                @test isapprox(pressure.Z, state.Z; rtol=1e-12)
                @test isapprox(pressure.Ares_J_mol, state.Ares_J_mol; rtol=1e-12)
            end
        end
    end
end

@testset "Independent thermodynamic identities and arbitrary parameters" begin
    T = 350.0
    P = 1.6e6
    x = [0.37, 0.63]
    m = [1.35, 2.47]
    sigma = [3.10, 3.85]
    energy = [97.4, 212.3]
    masses = [25.0, 51.0]
    kij = [0.0 0.02; 0.02 0.0]
    state = evaluate_state(T, P, x, m, sigma, energy, masses, kij, "stable")
    @test state.converged
    if state.converged
        rho = state.rho_mol_m3
        h = 1e-5
        below = evaluate_pressure(T, rho * (1.0 - h), x, m, sigma, energy, kij)
        above = evaluate_pressure(T, rho * (1.0 + h), x, m, sigma, energy, kij)
        numerical_Z_minus_one =
            (above.Ares_J_mol - below.Ares_J_mol) / (2.0 * h * R * T)
        @test isapprox(numerical_Z_minus_one, state.Z - 1.0;
                       atol=1e-7, rtol=2e-6)
        numerical_stiffness = (above.P_Pa - below.P_Pa) / (2.0 * h * rho)
        @test isapprox(numerical_stiffness, state.dp_drho_Pa_m3_mol;
                       atol=1e-4, rtol=2e-6)

        deltaT = T * h
        cold = evaluate_pressure(T - deltaT, rho, x, m, sigma, energy, kij)
        hot = evaluate_pressure(T + deltaT, rho, x, m, sigma, energy, kij)
        aT = (hot.Ares_J_mol / (R * (T + deltaT)) -
              cold.Ares_J_mol / (R * (T - deltaT))) / (2.0 * deltaT)
        predicted_H = R * T * (-T * aT + state.Z - 1.0)
        @test isapprox(predicted_H, state.Hres_J_mol; atol=1e-4, rtol=3e-6)

        @test isapprox(state.Sres_PT_J_mol_K,
                       state.Sres_J_mol_K + R * log(state.Z); atol=1e-12)
        @test isapprox(state.Gres_J_mol,
                       state.Hres_J_mol - T * state.Sres_PT_J_mol_K;
                       atol=1e-9, rtol=1e-12)
        @test isapprox(sum(x .* state.lnphi),
                       state.Gres_J_mol / (R * T); atol=1e-12)

        # Vary component mole amounts at fixed volume and temperature.
        # This verifies residual chemical potentials without unconstrained
        # composition inputs or dependence on the analytic gradient code.
        dn = 1e-5
        for component in 1:2
            plus = copy(x)
            minus = copy(x)
            plus[component] += dn
            minus[component] -= dn
            np = sum(plus)
            nm = sum(minus)
            ap = evaluate_pressure(T, rho * np, plus ./ np, m, sigma, energy, kij)
            am = evaluate_pressure(T, rho * nm, minus ./ nm, m, sigma, energy, kij)
            mu_numeric = (np * ap.Ares_J_mol - nm * am.Ares_J_mol) /
                         (2.0 * dn * R * T)
            @test isapprox(mu_numeric, state.lnphi[component] + log(state.Z);
                           atol=2e-7, rtol=2e-6)
        end

        permutation = [2, 1]
        reversed = evaluate_state(
            T, P, x[permutation], m[permutation], sigma[permutation],
            energy[permutation], masses[permutation], kij[permutation, permutation],
            "stable",
        )
        @test reversed.converged
        @test isapprox(reversed.rho_mol_m3, rho; rtol=1e-10)
        @test isapprox(reversed.Hres_J_mol, state.Hres_J_mol; rtol=1e-10)
        @test isapprox(reversed.lnphi, state.lnphi[permutation]; rtol=1e-9, atol=1e-10)
    end

    dilute = evaluate_pressure(500.0, 1e-8, x, m, sigma, energy, kij)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-8)
    @test abs(dilute.Ares_J_mol) < 1e-5

    pure = evaluate_state(300.0, 1e6, [1.0], [1.7], [3.5], [160.0],
                          [35.0], zeros(1, 1), "stable")
    @test pure.converged
    if pure.converged
        @test isapprox(pure.lnphi[1],
                       pure.Ares_J_mol / (R * 300.0) + pure.Z - 1.0 - log(pure.Z);
                       atol=1e-12)
    end
end

@testset "Titan phases and binary bubble equilibrium" begin
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    energy = [89.223, 150.03]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(90.0, 1.5e5, [0.2, 0.8], m, sigma,
                            energy, masses, kij, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, [0.2, 0.8], m, sigma,
                           energy, masses, kij, "vapor")
    @test liquid.converged
    @test vapor.converged
    if liquid.converged && vapor.converged
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    end

    x = [0.1, 0.9]
    bubble = bubble_point(110.0, x, m, sigma, energy, masses, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test all(v -> v > 0.0, bubble.y_vapor)
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=5e-15)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(110.0, bubble.P_Pa, x, m, sigma, energy, masses, kij, "liquid")
        v = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor, m, sigma,
                           energy, masses, kij, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            residual = log.(x) .+ l.lnphi .- log.(bubble.y_vapor) .- v.lnphi
            @test maximum(abs.(residual)) < 2e-7
            @test isapprox(l.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1e-8)
            @test isapprox(v.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1e-8)
        end
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, energy, masses, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end

    absent = bubble_point(600.0, [0.0, 1.0], m, sigma, energy, masses, kij)
    @test !absent.converged
end

@testset "Invalid inputs" begin
    x = [0.4, 0.6]
    m = [1.2, 2.0]
    sigma = [3.3, 3.7]
    energy = [90.0, 150.0]
    masses = [28.0, 16.0]
    kij = zeros(2, 2)
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, x, m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 0.0, x, m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [-0.1, 1.1], m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.4, 0.4], m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, [1.0], sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, m, sigma, [0.0, 150.0], kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, m, sigma, energy, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, m, sigma, energy, [0.1 0.0; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, sigma, energy, masses, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, sigma, energy, masses, kij, "V")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, sigma, energy, [0.0, 16.0], kij, "stable")
    @test_throws DomainError evaluate_pressure(300.0, 1e9, x, m, sigma, energy, kij)
end