using Test
using PCSAFT

const RTEST = 8.31446261815324
const PARAMETERS = [
    (mass = 28.0134, m = 1.2414, sigma = 3.2992, epsilon = 89.223),
    (mass = 16.0425, m = 1.0000, sigma = 3.7039, epsilon = 150.030),
    (mass = 44.0956, m = 2.0020, sigma = 3.6184, epsilon = 208.110),
    (mass = 86.1754, m = 3.0576, sigma = 3.7983, epsilon = 236.770)
]

function parameters(ids, k = 0.0)
    m = [PARAMETERS[i].m for i in ids]
    s = [PARAMETERS[i].sigma for i in ids]
    e = [PARAMETERS[i].epsilon for i in ids]
    mass = [PARAMETERS[i].mass for i in ids]
    K = zeros(length(ids), length(ids))
    if length(ids) == 2
        K[1, 2] = K[2, 1] = k
    end
    return m, s, e, mass, K
end

@testset "Frozen public reference" begin
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for row in rows[2:end]
        f = split(row, ',')
        label = f[1]
        T, P, x1 = parse.(Float64, f[2:4])
        c1, c2 = parse.(Int, f[5:6])
        k = parse(Float64, f[7])
        expected = parse.(Float64, f[8:12])
        ids = c2 == 0 ? [c1] : [c1, c2]
        x = c2 == 0 ? [1.0] : [x1, 1.0 - x1]
        m, s, e, mass, K = parameters(ids, k)
        @testset "$label" begin
            q = evaluate_state(T, P, x, m, s, e, mass, K, "stable")
            @test q.converged
            @test isapprox(q.rho_mol_m3, expected[1]; rtol = 3e-4, atol = 0.02)
            @test isapprox(q.Z, expected[2]; rtol = 1e-4, atol = 6e-5)
            @test isapprox(q.Ares_J_mol, expected[3]; rtol = 8e-4, atol = 0.04)
            @test isapprox(q.Hres_J_mol, expected[4]; rtol = 8e-4, atol = 0.15)
            @test isapprox(q.Sres_J_mol_K, expected[5]; rtol = 2e-3, atol = 0.003)
            if q.converged
                pressure = evaluate_pressure(T, q.rho_mol_m3, x, m, s, e, K)
                @test pressure.converged
                @test isapprox(pressure.P_Pa, P; rtol = 1e-7)
                @test isapprox(q.Z, P / (q.rho_mol_m3 * RTEST * T); rtol = 1e-7)
                @test isapprox(
                    sum(x .* q.lnphi),
                    q.Ares_J_mol / (RTEST * T) + q.Z - 1.0 - log(q.Z);
                    atol = 2e-11
                )
                @test isapprox(
                    q.Hres_J_mol,
                    q.Ares_J_mol + T * q.Sres_J_mol_K +
                    RTEST * T * (q.Z - 1.0);
                    rtol = 2e-12, atol = 2e-10
                )
                @test isapprox(
                    q.Sres_TP_J_mol_K,
                    q.Sres_J_mol_K + RTEST * log(q.Z);
                    atol = 2e-12
                )
            end
        end
    end
end

function fivepoint(f, z, h)
    return (f(z - 2h) - 8f(z - h) + 8f(z + h) - f(z + 2h)) / (12h)
end

@testset "Independent derivative checks" begin
    m, s, e, mass, K = parameters([2, 3], 0.017)
    x = [0.37, 0.63]
    T, rho = 410.0, 2200.0
    q = evaluate_pressure(T, rho, x, m, s, e, K)
    @test q.converged
    alpha_density(r) = evaluate_pressure(T, r, x, m, s, e, K).Ares_J_mol /
                       (RTEST * T)
    ad = fivepoint(alpha_density, rho, 1e-3 * rho)
    @test isapprox(q.Z, 1.0 + rho * ad; rtol = 2e-7, atol = 2e-8)

    state = evaluate_state(T, q.P_Pa, x, m, s, e, mass, K, "stable")
    @test state.converged
    if state.converged
        density = state.rho_mol_m3
        alpha_temperature(t) =
            evaluate_pressure(t, density, x, m, s, e, K).Ares_J_mol / (RTEST * t)
        at = fivepoint(alpha_temperature, T, T * 1e-4)
        @test isapprox(
            state.Hres_J_mol / (RTEST * T), -T * at + state.Z - 1.0;
            rtol = 3e-7, atol = 3e-8
        )
    end

    t, xx, model = PCSAFT._prepare(T, x, m, s, e, K)
    raw = PCSAFT._raw(t, rho, xx, model)
    for i in 1:2
        function unconstrained(z)
            trial = copy(x)
            trial[i] = z
            return PCSAFT._kernel(T, rho, trial, model).a
        end
        finite_difference = fivepoint(unconstrained, x[i], 1e-4)
        @test isapprox(raw.ax[i], finite_difference; rtol = 2e-7, atol = 2e-8)
    end
end

@testset "Limits, permutations, and validation" begin
    m, s, e, mass, K = parameters([1, 2], 0.03)
    x = [0.29, 0.71]
    a = evaluate_state(298.15, 8e6, x, m, s, e, mass, K, "stable")
    b = evaluate_state(298.15, 8e6, reverse(x), reverse(m), reverse(s),
                       reverse(e), reverse(mass), K[2:-1:1, 2:-1:1], "stable")
    @test a.converged && b.converged
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol = 1e-9)
    @test isapprox(a.lnphi, reverse(b.lnphi); rtol = 1e-9, atol = 1e-10)

    zero_density = evaluate_pressure(300.0, 0.0, x, m, s, e, K)
    @test zero_density.converged
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1e-6, x, m, s, e, K)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol = 1e-8)

    mp, sp, ep, massp, Kp = parameters([2])
    pure = evaluate_state(298.15, 1e6, [1.0], mp, sp, ep, massp, Kp, "stable")
    endpoint = evaluate_state(298.15, 1e6, [0.0, 1.0], m, s, e, mass, K, "stable")
    @test pure.converged && endpoint.converged
    @test isapprox(pure.rho_mol_m3, endpoint.rho_mol_m3; rtol = 1e-9)
    @test isapprox(pure.lnphi[1], endpoint.lnphi[2]; atol = 1e-10)

    @test_throws ArgumentError evaluate_state(
        -1.0, 1e5, x, m, s, e, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, x, m, s, e, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, x, m, s, e, mass, K, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.2, 0.2], m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, x, m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, x, m, s, e, [0.0 0.01; 0.02 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, x, m, s, e, [1.0], K, "stable")
    outside = evaluate_pressure(300.0, 1e12, x, m, s, e, K)
    @test !outside.converged
end

@testset "Binary coexistence and pure endpoints" begin
    m, s, e, mass, K = parameters([3, 4])
    T, x = 300.0, [0.5, 0.5]
    bubble = bubble_point(T, x, m, s, e, mass, K)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol = 1e-13)
        @test all(y -> 0.0 < y < 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(T, bubble.P_Pa, x, m, s, e, mass, K, "liquid")
        vapor = evaluate_state(T, bubble.P_Pa, bubble.y_vapor,
                               m, s, e, mass, K, "vapor")
        @test liquid.converged && vapor.converged
        @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol = 2e-6)
        @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol = 2e-6)
        @test maximum(abs.(
            log.(x) .+ liquid.lnphi .-
            log.(bubble.y_vapor) .- vapor.lnphi)) < 2e-6
    end

    endpoint = bubble_point(T, [1.0, 0.0], m, s, e, mass, K)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        liquid = evaluate_state(T, endpoint.P_Pa, [1.0, 0.0],
                                m, s, e, mass, K, "liquid")
        vapor = evaluate_state(T, endpoint.P_Pa, [1.0, 0.0],
                               m, s, e, mass, K, "vapor")
        @test liquid.converged && vapor.converged
        @test abs(liquid.lnphi[1] - vapor.lnphi[1]) < 1e-6
    end
end