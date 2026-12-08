using Test
using PCSAFT

const PARAMS = Dict(
    "N2" => (28.0134, 1.2414, 3.2992, 89.223),
    "CH4" => (16.0425, 1.0000, 3.7039, 150.030),
    "propane" => (44.0956, 2.0020, 3.6184, 208.110),
    "n-hexane" => (86.1754, 3.0576, 3.7983, 236.770)
)

@testset "Supplied rounded public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_states.csv"))
    for line in lines[2:end]
        fields = split(line, ','; keepempty=true)
        id = fields[1]
        names = isempty(fields[3]) ? [fields[2]] : [fields[2], fields[3]]
        parameters = [PARAMS[name] for name in names]
        masses = [v[1] for v in parameters]
        m = [v[2] for v in parameters]
        sigma = [v[3] for v in parameters]
        epsilon = [v[4] for v in parameters]
        T = parse(Float64, fields[4])
        P = parse(Float64, fields[5])
        x1 = parse(Float64, fields[6])
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(length(names), length(names))
        if length(names) == 2 && names == ["N2", "CH4"]
            kij[1, 2] = 0.03
            kij[2, 1] = 0.03
        end
        expected = parse.(Float64, fields[7:11])
        @testset "$id" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, expected[1]; rtol=5e-5, atol=0.05)
                @test isapprox(s.Z, expected[2]; rtol=0.0, atol=1.5e-4)
                @test isapprox(s.Ares_J_mol, expected[3]; rtol=4e-4, atol=0.01)
                @test isapprox(s.Hres_J_mol, expected[4]; rtol=4e-4, atol=0.10)
                @test isapprox(s.Sres_J_mol_K, expected[5]; rtol=4e-4, atol=0.002)
                p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test p.converged
                @test isapprox(p.P_Pa, P; rtol=2e-8)
                @test isapprox(P / (s.rho_mol_m3 * PCSAFT.R * T), s.Z; rtol=2e-8)
                @test isapprox(
                    s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                    s.Gres_J_mol; rtol=1e-10, atol=1e-8
                )
                @test isapprox(
                    s.Sres_TP_J_mol_K - s.Sres_J_mol_K,
                    PCSAFT.R * log(s.Z); rtol=1e-10, atol=1e-10
                )
                @test isapprox(
                    s.Hres_J_mol - T * s.Sres_J_mol_K,
                    s.Ares_J_mol + PCSAFT.R * T * (s.Z - 1.0);
                    rtol=1e-10, atol=1e-8
                )
                @test isapprox(
                    sum(x .* s.lnphi), s.Gres_J_mol / (PCSAFT.R * T);
                    rtol=1e-10, atol=1e-10
                )
            end
        end
    end
end

@testset "Independent derivative and permutation checks" begin
    T = 298.15
    P = 8.0e6
    x = [0.4, 0.6]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        reduced(Tv, rv, xv) =
            evaluate_pressure(Tv, rv, xv, m, sigma, epsilon, kij).Ares_J_mol /
            (PCSAFT.R * Tv)
        ht = 0.001
        at = (reduced(T + ht, rho, x) - reduced(T - ht, rho, x)) / (2.0 * ht)
        at_from_h = (s.Z - 1.0 - s.Hres_J_mol / (PCSAFT.R * T)) / T
        @test isapprox(at, at_from_h; rtol=5e-6, atol=1e-9)
        @test isapprox(
            s.Sres_J_mol_K, PCSAFT.R * (-T * at - reduced(T, rho, x));
            rtol=5e-6, atol=1e-7
        )
        hr = rho * 1e-4
        ar = (reduced(T, rho + hr, x) - reduced(T, rho - hr, x)) / (2.0 * hr)
        @test isapprox(rho * ar, s.Z - 1.0; rtol=5e-6, atol=1e-7)
        hp = evaluate_pressure(T, rho + hr, x, m, sigma, epsilon, kij)
        hm = evaluate_pressure(T, rho - hr, x, m, sigma, epsilon, kij)
        pc = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
        @test isapprox(
            (hp.P_Pa - hm.P_Pa) / (2.0 * hr), pc.dP_drho_Pa_m3_mol;
            rtol=5e-6
        )
        hx = 1e-5
        ax = (
            reduced(T, rho, [x[1] + hx, x[2] - hx]) -
            reduced(T, rho, [x[1] - hx, x[2] + hx])
        ) / (2.0 * hx)
        @test isapprox(ax, s.lnphi[1] - s.lnphi[2]; rtol=5e-6, atol=1e-7)
        permuted = evaluate_state(
            T, P, reverse(x), reverse(m), reverse(sigma), reverse(epsilon),
            reverse(masses), kij[2:-1:1, 2:-1:1], "stable"
        )
        @test permuted.converged
        @test isapprox(permuted.rho_mol_m3, rho; rtol=1e-9)
        @test isapprox(permuted.Ares_J_mol, s.Ares_J_mol; rtol=1e-9)
        @test all(isapprox.(reverse(permuted.lnphi), s.lnphi; rtol=1e-8, atol=1e-10))
        @test isapprox(s.rho_kg_m3, rho * sum(x .* masses) * 1e-3; rtol=1e-12)
    end
end

@testset "Dilute limit and input validation" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mw = [16.0425]
    kij = zeros(1, 1)
    z = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, kij)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
    dilute = evaluate_pressure(300.0, 1e-6, [1.0], m, sigma, epsilon, kij)
    @test dilute.converged
    @test isapprox(dilute.P_Pa, 1e-6 * PCSAFT.R * 300.0; rtol=1e-7)
    @test isapprox(dilute.Z, 1.0; atol=1e-7)
    @test_throws ArgumentError evaluate_state(
        0.0, 1e5, [1.0], m, sigma, epsilon, mw, kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], m, sigma, epsilon, mw, kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [0.5], m, sigma, epsilon, mw, kij, "stable"
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], m, sigma, epsilon, kij
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], m, [3.0, 4.0], epsilon, kij
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [0.5, 0.5], [1.0, 2.0], [3.0, 4.0],
        [150.0, 200.0], [16.0, 30.0], [0.0 0.1; 0.2 0.0], "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], m, sigma, epsilon, mw, kij, "unknown"
    )
end

@testset "Binary bubble point and pure endpoint" begin
    T = 300.0
    x = [0.5, 0.5]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    masses = [44.0956, 86.1754]
    kij = zeros(2, 2)
    b = bubble_point(T, x, m, sigma, epsilon, masses, kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-12)
        @test all(v -> 0.0 < v < 1.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        liquid = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, masses, kij, "liquid")
        vapor = evaluate_state(
            T, b.P_Pa, b.y_vapor, m, sigma, epsilon, masses, kij, "vapor"
        )
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            residual = log.(x) .+ liquid.lnphi .- log.(b.y_vapor) .- vapor.lnphi
            @test maximum(abs.(residual)) < 2e-7
            @test isapprox(liquid.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
            @test isapprox(vapor.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
        end
    end
    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, masses, kij)
    pure = bubble_point(
        T, [1.0], [m[1]], [sigma[1]], [epsilon[1]], [masses[1]], zeros(1, 1)
    )
    @test endpoint.converged && pure.converged
    if endpoint.converged && pure.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test isapprox(endpoint.P_Pa, pure.P_Pa; rtol=1e-8)
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end