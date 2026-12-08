using Test
using PCSAFT

const FIXTURE_PARAMETERS = Dict(
    "N2" => (m = 1.2414, sigma = 3.2992, epsilon = 89.223, M = 28.0134),
    "CH4" => (m = 1.0000, sigma = 3.7039, epsilon = 150.030, M = 16.0425),
    "propane" => (m = 2.0020, sigma = 3.6184, epsilon = 208.110, M = 44.0956),
    "n-hexane" => (m = 3.0576, sigma = 3.7983, epsilon = 236.770, M = 86.1754)
)

@testset "Supplied public references" begin
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in rows[2:end]
        isempty(strip(line)) && continue
        fields = split(line, ','; keepempty = true)
        identifier = fields[1]
        T, P, x1 = parse.(Float64, fields[2:4])
        names = isempty(fields[6]) ? [fields[5]] : [fields[5], fields[6]]
        parameters = [FIXTURE_PARAMETERS[name] for name in names]
        n = length(parameters)
        m = [p.m for p in parameters]
        sigma = [p.sigma for p in parameters]
        epsilon = [p.epsilon for p in parameters]
        masses = [p.M for p in parameters]
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = parse(Float64, fields[7])
            kij[2, 1] = kij[1, 2]
        end
        expected = parse.(Float64, fields[8:13])
        @testset "$identifier" begin
            state = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
            @test state.converged
            if state.converged
                # Printed references have limited precision and may use slightly
                # different physical constants. Identity tests below are tighter.
                @test isapprox(state.rho_mol_m3, expected[1]; rtol = 5e-4, atol = 0.03)
                @test isapprox(state.rho_mass_kg_m3, expected[2]; rtol = 5e-4, atol = 0.02)
                @test isapprox(state.Z, expected[3]; rtol = 2e-4, atol = 8e-5)
                @test isapprox(state.Ares_J_mol, expected[4]; rtol = 1e-3, atol = 0.05)
                @test isapprox(state.Hres_J_mol, expected[5]; rtol = 2e-3, atol = 0.1)
                @test isapprox(state.Sres_J_mol_K, expected[6]; rtol = 2e-3, atol = 0.003)
                pressure = evaluate_pressure(
                    T, state.rho_mol_m3, x, m, sigma, epsilon, kij
                )
                @test pressure.converged
                @test isapprox(pressure.P_Pa, P; rtol = 5e-8, atol = 1e-7)
                @test isapprox(
                    state.Hres_J_mol - T * state.Sres_PT_J_mol_K,
                    state.Gres_J_mol; rtol = 2e-12, atol = 1e-8
                )
                @test isapprox(
                    state.Hres_J_mol - T * state.Sres_J_mol_K,
                    state.Ares_J_mol + PCSAFT.R * T * (state.Z - 1.0);
                    rtol = 2e-12, atol = 1e-8
                )
            end
        end
    end
end

@testset "Limits and independent derivative checks" begin
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    x = [0.3, 0.7]
    kij = [0.0 0.017; 0.017 0.0]
    model = PCSAFT._model(m, sigma, epsilon, kij)
    T = 500.0
    rho = 500.0

    vacuum = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0

    dilute = evaluate_pressure(T, 1e-6, x, m, sigma, epsilon, kij)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol = 1e-7)
    @test isapprox(dilute.P_Pa, 1e-6 * PCSAFT.R * T; rtol = 1e-7)

    core = PCSAFT._core(T, rho, x, model)
    hrho = rho * 1e-4
    derivative_rho = (
        PCSAFT._core(T, rho + hrho, x, model).a -
        PCSAFT._core(T, rho - hrho, x, model).a
    ) / (2.0 * hrho)
    @test isapprox(core.Z, 1.0 + rho * derivative_rho; rtol = 2e-7, atol = 1e-9)

    thermo = PCSAFT._thermo(T, rho, x, model)
    @test thermo !== nothing
    if thermo !== nothing
        hT = T * 1e-4
        derivative_T = (
            PCSAFT._core(T + hT, rho, x, model).a -
            PCSAFT._core(T - hT, rho, x, model).a
        ) / (2.0 * hT)
        @test isapprox(thermo.aT, derivative_T; rtol = 2e-7, atol = 1e-10)

        # Finite differences of total residual Helmholtz energy at fixed V,T
        # independently check the unconstrained-composition chemical potentials.
        function total_reduced_helmholtz(amounts)
            total = sum(amounts)
            composition = amounts ./ total
            return total * PCSAFT._core(T, rho * total, composition, model).a
        end
        for i in 1:2
            h = 1e-6
            plus, minus = copy(x), copy(x)
            plus[i] += h
            minus[i] -= h
            mu = (total_reduced_helmholtz(plus) -
                  total_reduced_helmholtz(minus)) / (2.0 * h)
            @test isapprox(
                thermo.lnphi[i], mu - log(thermo.Z);
                rtol = 2e-6, atol = 2e-8
            )
        end
    end

    # Two identical species must reduce to the same pure EOS.
    pure = evaluate_pressure(400.0, 1500.0, [1.0], [2.0020],
                             [3.6184], [208.11], zeros(1, 1))
    duplicated = evaluate_pressure(400.0, 1500.0, [0.27, 0.73],
                                   [2.0020, 2.0020], [3.6184, 3.6184],
                                   [208.11, 208.11], zeros(2, 2))
    @test pure.converged && duplicated.converged
    @test isapprox(pure.Z, duplicated.Z; rtol = 1e-12, atol = 1e-12)
    @test isapprox(pure.Ares_J_mol, duplicated.Ares_J_mol; rtol = 1e-12, atol = 1e-9)

    # Published PC-SAFT segment numbers can be below one.
    argon = evaluate_pressure(300.0, 1000.0, [1.0], [0.9285],
                              [3.4784], [122.23], zeros(1, 1))
    @test argon.converged
end

@testset "Permutation and zero-composition behavior" begin
    T, P = 423.15, 8e6
    x = [0.25, 0.75]
    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    masses = [16.0425, 44.0956]
    kij = [0.0 0.025; 0.025 0.0]
    state = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
    reversed = evaluate_state(
        T, P, reverse(x), reverse(m), reverse(sigma), reverse(epsilon),
        reverse(masses), kij[[2, 1], [2, 1]], "stable"
    )
    @test state.converged && reversed.converged
    if state.converged && reversed.converged
        @test isapprox(state.rho_mol_m3, reversed.rho_mol_m3; rtol = 1e-9)
        @test isapprox(state.Hres_J_mol, reversed.Hres_J_mol; rtol = 1e-9)
        @test isapprox(state.lnphi, reverse(reversed.lnphi); rtol = 1e-8, atol = 1e-10)
    end
    endpoint = evaluate_state(
        T, P, [1.0, 0.0], m, sigma, epsilon, masses, kij, "stable"
    )
    @test endpoint.converged
    @test all(isfinite, endpoint.lnphi)
end

@testset "Binary bubble equilibrium" begin
    T = 330.0
    x = [0.5, 0.5]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    masses = [44.0956, 86.1754]
    kij = zeros(2, 2)
    bubble = bubble_point(T, x, m, sigma, epsilon, masses, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol = 1e-14)
        @test all(v -> 0.0 < v < 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(
            T, bubble.P_Pa, x, m, sigma, epsilon, masses, kij, "liquid"
        )
        vapor = evaluate_state(
            T, bubble.P_Pa, bubble.y_vapor, m, sigma, epsilon, masses, kij, "vapor"
        )
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            residual = log.(x) .+ liquid.lnphi .-
                       log.(bubble.y_vapor) .- vapor.lnphi
            @test maximum(abs.(residual)) < 2e-7
            @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol = 1e-7)
            @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol = 1e-7)
        end
    end

    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, masses, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end

@testset "Input validation and domain failures" begin
    m, sigma, epsilon = [1.0], [3.7039], [150.03]
    mass, kij = [16.0425], zeros(1, 1)
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [1.0], [0.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [1.0], m, [-1.0], epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [1.0], m, sigma, epsilon, ones(1, 1))
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], m, sigma, epsilon, mass, kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], m, sigma, epsilon, mass, kij, "unknown"
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 1.0],
        [3.7, 3.7], [150.0, 150.0], [0.0 0.1; 0.0 0.0]
    )
    @test_throws ArgumentError bubble_point(
        150.0, [1.0], m, sigma, epsilon, mass, kij
    )
    outside = evaluate_pressure(300.0, 1e9, [1.0], m, sigma, epsilon, kij)
    @test !outside.converged
end