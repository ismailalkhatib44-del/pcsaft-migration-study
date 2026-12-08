using Test
using PCSAFT

const GAS_R = 8.31446261815324

# Explicit test fixtures from the supplied packet, not a runtime database.
const FIXTURES = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

@testset "Frozen public states" begin
    path = joinpath(@__DIR__, "..", "data", "public_states.csv")
    rows = readlines(path)
    @test length(rows) == 21
    for line in rows[2:end]
        cells = split(line, ','; keepempty=true)
        @test length(cells) == 12
        id = cells[1]
        T = parse(Float64, cells[2])
        P = parse(Float64, cells[3])
        x1 = parse(Float64, cells[4])
        names = isempty(cells[6]) ? [cells[5]] : [cells[5], cells[6]]
        components = [FIXTURES[name] for name in names]
        m = [component.m for component in components]
        sigma = [component.sigma for component in components]
        epsilon = [component.epsilon for component in components]
        mass = [component.mass for component in components]
        n = length(names)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = kij[2, 1] = parse(Float64, cells[7])
        end
        expected_rho = parse(Float64, cells[8])
        expected_z = parse(Float64, cells[9])
        expected_a = parse(Float64, cells[10])
        expected_h = parse(Float64, cells[11])
        expected_s = parse(Float64, cells[12])

        @testset "$id" begin
            state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test state.converged
            if state.converged
                @test isapprox(state.rho_mol_m3, expected_rho;
                               rtol=3.0e-4, atol=0.05)
                @test isapprox(state.Z, expected_z; rtol=0.0, atol=6.0e-5)
                @test isapprox(state.Ares_J_mol, expected_a;
                               rtol=4.0e-4, atol=0.05)
                @test isapprox(state.Hres_J_mol, expected_h;
                               rtol=5.0e-4, atol=0.30)
                @test isapprox(state.Sres_J_mol_K, expected_s;
                               rtol=1.0e-3, atol=0.01)
                fixed = evaluate_pressure(
                    T, state.rho_mol_m3, x, m, sigma, epsilon, kij
                )
                @test fixed.converged
                @test isapprox(fixed.P_Pa, P; rtol=3.0e-8, atol=1.0e-5)
                @test isapprox(fixed.Ares_J_mol, state.Ares_J_mol;
                               rtol=1.0e-11, atol=1.0e-8)
                @test all(isfinite, state.lnphi)
            end
        end
    end
end

@testset "Dilute and hard-sphere limits" begin
    m = [1.0]
    sigma = [3.5]
    epsilon = [150.0]
    kij = zeros(1, 1)
    zero_density = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, kij)
    @test zero_density.converged
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1.0e-7, [1.0], m, sigma, epsilon, kij)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-9)
    @test abs(dilute.Ares_J_mol) < 1.0e-6

    # epsilon = 0 gives a temperature-independent hard-sphere diameter.
    T = 350.0
    rho = 4000.0
    diameter = 0.88 * sigma[1]
    eta = (pi / 6.0) * rho * 6.02214076e23 * 1.0e-30 * diameter ^ 3
    expected_z = (1.0 + eta + eta ^ 2 - eta ^ 3) / (1.0 - eta) ^ 3
    expected_a = (4.0 * eta - 3.0 * eta ^ 2) / (1.0 - eta) ^ 2
    hard_sphere = evaluate_pressure(T, rho, [1.0], m, sigma, [0.0], kij)
    @test hard_sphere.converged
    @test isapprox(hard_sphere.Z, expected_z; rtol=1.0e-12)
    @test isapprox(hard_sphere.Ares_J_mol / (GAS_R * T), expected_a;
                   rtol=1.0e-12)
end

@testset "Derivative identities and parameterized mixture" begin
    T = 450.0
    rho = 1000.0
    x = [0.25, 0.75]
    m = [0.93, 3.7]
    sigma = [3.25, 3.91]
    epsilon = [105.0, 235.0]
    mass = [23.7, 109.2]
    kij = [0.0 -0.017; -0.017 0.0]

    fixed = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    @test fixed.converged
    @test fixed.P_Pa > 0.0
    state = evaluate_state(
        T, fixed.P_Pa, x, m, sigma, epsilon, mass, kij, "stable"
    )
    @test state.converged
    if state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=3.0e-8)
        h_rho = rho * 1.0e-4
        plus = evaluate_pressure(T, rho + h_rho, x, m, sigma, epsilon, kij)
        minus = evaluate_pressure(T, rho - h_rho, x, m, sigma, epsilon, kij)
        da_drho = (plus.Ares_J_mol - minus.Ares_J_mol) /
                  (2.0 * h_rho * GAS_R * T)
        @test isapprox(fixed.Z, 1.0 + rho * da_drho;
                       rtol=2.0e-7, atol=1.0e-8)

        h_T = T * 1.0e-4
        warmer = evaluate_pressure(T + h_T, rho, x, m, sigma, epsilon, kij)
        cooler = evaluate_pressure(T - h_T, rho, x, m, sigma, epsilon, kij)
        da_dT = (
            warmer.Ares_J_mol / (GAS_R * (T + h_T)) -
            cooler.Ares_J_mol / (GAS_R * (T - h_T))
        ) / (2.0 * h_T)
        expected_h = GAS_R * T * (-T * da_dT + fixed.Z - 1.0)
        @test isapprox(state.Hres_J_mol, expected_h;
                       rtol=5.0e-7, atol=1.0e-5)

        @test isapprox(
            state.Sres_PT_J_mol_K,
            state.Sres_J_mol_K + GAS_R * log(state.Z);
            rtol=1.0e-12, atol=1.0e-10
        )
        @test isapprox(
            state.Gres_J_mol,
            state.Hres_J_mol - T * state.Sres_PT_J_mol_K;
            rtol=1.0e-12, atol=1.0e-8
        )
        reduced_g = state.Ares_J_mol / (GAS_R * T) +
                    state.Z - 1.0 - log(state.Z)
        @test isapprox(sum(x .* state.lnphi), reduced_g;
                       rtol=1.0e-12, atol=1.0e-10)

        permuted = evaluate_state(
            T, fixed.P_Pa, reverse(x), reverse(m), reverse(sigma),
            reverse(epsilon), reverse(mass), kij[[2, 1], [2, 1]], "stable"
        )
        @test permuted.converged
        if permuted.converged
            @test isapprox(permuted.rho_mol_m3, state.rho_mol_m3; rtol=1.0e-10)
            @test isapprox(permuted.Ares_J_mol, state.Ares_J_mol;
                           rtol=1.0e-10, atol=1.0e-8)
            @test all(isapprox.(
                permuted.lnphi, reverse(state.lnphi);
                rtol=1.0e-10, atol=1.0e-9
            ))
        end
    end
end

@testset "Input validation" begin
    m, sigma, epsilon, mass = [1.0], [3.7039], [150.03], [16.0425]
    k = zeros(1, 1)
    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e6, [1.0], m, sigma, epsilon, mass, k, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], m, sigma, epsilon, mass, k, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, [0.8], m, sigma, epsilon, mass, k, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, [1.0], m, sigma, epsilon, mass, k, "unknown"
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], m, sigma, epsilon, k
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, [1.0], m, [3.7, 3.8], epsilon, k
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, [1.0], m, sigma, [-1.0], k
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0e7, [1.0], m, sigma, epsilon, k
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, [0.5, 0.5], [1.0, 2.0], [3.7, 3.8],
        [150.0, 200.0], [0.0 0.1; 0.2 0.0]
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, [1.0], m, sigma, epsilon, reshape([0.1], 1, 1)
    )
end

@testset "Pure saturation and binary bubble equilibrium" begin
    methane = FIXTURES["CH4"]
    pure = bubble_point(
        150.0, [1.0], [methane.m], [methane.sigma], [methane.epsilon],
        [methane.mass], zeros(1, 1)
    )
    @test pure.converged
    if pure.converged
        @test pure.P_Pa > 0.0
        @test pure.y_vapor == [1.0]
        @test pure.rho_liquid_mol_m3 > pure.rho_vapor_mol_m3
        liquid = evaluate_state(
            150.0, pure.P_Pa, [1.0], [methane.m], [methane.sigma],
            [methane.epsilon], [methane.mass], zeros(1, 1), "liquid"
        )
        vapor = evaluate_state(
            150.0, pure.P_Pa, [1.0], [methane.m], [methane.sigma],
            [methane.epsilon], [methane.mass], zeros(1, 1), "vapor"
        )
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            @test abs(liquid.lnphi[1] - vapor.lnphi[1]) < 2.0e-6
            @test liquid.rho_mol_m3 > vapor.rho_mol_m3
        end
    end

    components = [FIXTURES["propane"], FIXTURES["n-hexane"]]
    m = [component.m for component in components]
    sigma = [component.sigma for component in components]
    epsilon = [component.epsilon for component in components]
    mass = [component.mass for component in components]
    kij = zeros(2, 2)
    T, x = 330.0, [0.5, 0.5]
    bubble = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test all(v -> v > 0.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(
            T, bubble.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid"
        )
        vapor = evaluate_state(
            T, bubble.P_Pa, bubble.y_vapor, m, sigma, epsilon, mass, kij, "vapor"
        )
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            fugacity_error = log.(x) .+ liquid.lnphi .-
                             log.(bubble.y_vapor) .- vapor.lnphi
            @test maximum(abs.(fugacity_error)) < 2.0e-6
            @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3;
                           rtol=3.0e-5)
            @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3;
                           rtol=3.0e-5)
        end
    end

    absent = bubble_point(
        400.0, [1.0], [methane.m], [methane.sigma], [methane.epsilon],
        [methane.mass], zeros(1, 1)
    )
    @test !absent.converged
end