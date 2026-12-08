using Test
using TitanPCSAFT

const COMPONENTS = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    "CH4" => (m=1.0, sigma=3.7039, epsilon=150.030, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

@testset "Supplied rounded public reference states" begin
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for row in rows[2:end]
        fields = split(row, ','; keepempty=true)
        case = fields[1]
        T, P = parse.(Float64, fields[2:3])
        names = isempty(fields[5]) ? [fields[4]] : [fields[4], fields[5]]
        components = [COMPONENTS[name] for name in names]
        n = length(components)
        x1 = parse(Float64, fields[6])
        x = n == 1 ? [1.0] : [x1, 1 - x1]
        m = [c.m for c in components]
        sigma = [c.sigma for c in components]
        epsilon = [c.epsilon for c in components]
        mass = [c.mass for c in components]
        k = zeros(n, n)
        if n == 2 && names == ["N2", "CH4"]
            k[1, 2] = k[2, 1] = 0.03
        end
        expected = parse.(Float64, fields[7:10])
        @testset "$case" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
            @test s.converged
            @test isapprox(s.rho_mol_m3, expected[1]; rtol=5e-4, atol=0.03)
            @test isapprox(s.Ares_J_mol, expected[2]; rtol=8e-4, atol=0.08)
            @test isapprox(s.Hres_J_mol, expected[3]; rtol=8e-4, atol=0.15)
            @test isapprox(s.Sres_J_mol_K, expected[4]; rtol=2e-3, atol=0.003)
            fixed = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
            @test isapprox(fixed.P_Pa, P; rtol=3e-9, atol=2e-6)
            @test isapprox(s.Z, P / (R * T * s.rho_mol_m3); rtol=3e-9)
            @test isapprox(s.Gres_J_mol,
                           s.Hres_J_mol - T * s.Sres_PT_J_mol_K;
                           rtol=1e-11, atol=1e-9)
            @test isapprox(sum(x .* s.lnphi) * R * T,
                           s.Gres_J_mol; rtol=1e-11, atol=1e-9)
        end
    end
end

@testset "Thermodynamic consistency and limits" begin
    T = 310.0
    rho = 2700.0
    x = [0.31, 0.69]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    k = [0.0 0.03; 0.03 0.0]
    base = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    h = rho * 1e-5
    minus = evaluate_pressure(T, rho - h, x, m, sigma, epsilon, k)
    plus = evaluate_pressure(T, rho + h, x, m, sigma, epsilon, k)
    derivative_a = (plus.Ares_J_mol - minus.Ares_J_mol) / (2 * h * R * T)
    @test isapprox(base.Z, 1 + rho * derivative_a; rtol=2e-8, atol=1e-9)

    state = evaluate_state(T, base.P_Pa, x, m, sigma, epsilon, mass, k, "stable")
    ht = T * 1e-5
    am = evaluate_pressure(T - ht, rho, x, m, sigma, epsilon, k).Ares_J_mol
    ap = evaluate_pressure(T + ht, rho, x, m, sigma, epsilon, k).Ares_J_mol
    @test isapprox(state.Sres_J_mol_K, -(ap - am) / (2 * ht);
                   rtol=2e-7, atol=1e-7)

    permutation = [2, 1]
    swapped = evaluate_state(T, base.P_Pa, x[permutation], m[permutation],
                             sigma[permutation], epsilon[permutation],
                             mass[permutation], k[permutation, permutation], "stable")
    @test isapprox(swapped.rho_mol_m3, state.rho_mol_m3; rtol=1e-10)
    @test isapprox(swapped.lnphi[permutation], state.lnphi; rtol=1e-9, atol=1e-10)

    zero_state = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test zero_state.P_Pa == 0
    @test zero_state.Z == 1
    @test zero_state.Ares_J_mol == 0
    dilute = evaluate_state(T, 0.1, x, m, sigma, epsilon, mass, k, "vapor")
    @test abs(dilute.Z - 1) < 1e-7
    @test maximum(abs.(dilute.lnphi)) < 1e-7

    @test_throws ArgumentError evaluate_pressure(0.0, rho, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, -rho, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.2, 0.3], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [-0.1, 1.1], m, sigma, epsilon, k)
    @test_throws DimensionMismatch evaluate_pressure(T, rho, x, [1.0], sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, sigma, epsilon,
                                                 [0.0 0.03; 0.04 0.0])
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(T, 1e5, x, m, sigma, epsilon, mass, k, "unknown")
end

@testset "Titan binary bubble consistency" begin
    T = 110.0
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    k = [0.0 0.03; 0.03 0.0]
    b = bubble_point(T, x, m, sigma, epsilon, mass, k)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test all(v -> 0 <= v <= 1, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        liquid = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        vapor = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, k, "vapor")
        residual = log.(x) .+ liquid.lnphi .- log.(b.y_vapor) .- vapor.lnphi
        @test maximum(abs.(residual)) < 2e-7
        @test isapprox(liquid.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(vapor.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
    end
end