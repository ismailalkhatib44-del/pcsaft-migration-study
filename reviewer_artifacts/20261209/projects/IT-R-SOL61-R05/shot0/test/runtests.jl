using Test
using TitanPCSAFT

const COMPONENTS = Dict(
    "N2" => (28.0134, 1.2414, 3.2992, 89.223),
    "CH4" => (16.0425, 1.0000, 3.7039, 150.030),
    "propane" => (44.0956, 2.0020, 3.6184, 208.110),
    "n-hexane" => (86.1754, 3.0576, 3.7983, 236.770),
)

@testset "Frozen public reference states" begin
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))[2:end]
    @test length(rows) == 20
    for line in rows
        fields = split(line, ','; keepempty=true)
        names = isempty(fields[2]) ? [fields[1]] : [fields[1], fields[2]]
        pars = [COMPONENTS[name] for name in names]
        mass = [p[1] for p in pars]
        m = [p[2] for p in pars]
        sigma = [p[3] for p in pars]
        epsilon = [p[4] for p in pars]
        values = parse.(Float64, fields[3:end])
        T, P, x1, expected_rho, expected_Z, expected_A, expected_H, expected_S = values
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        K = zeros(length(x), length(x))
        if names == ["N2", "CH4"]
            K[1, 2] = K[2, 1] = 0.030
        end
        result = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")
        @test result.converged
        @test isapprox(result.rho_mol_m3, expected_rho; rtol=3.0e-4, atol=0.03)
        @test isapprox(result.Z, expected_Z; atol=1.5e-4)
        @test isapprox(result.Ares_J_mol, expected_A; rtol=4.0e-4, atol=0.01)
        @test isapprox(result.Hres_J_mol, expected_H; rtol=4.0e-4, atol=0.04)
        @test isapprox(result.Sres_J_mol_K, expected_S; rtol=8.0e-4, atol=0.002)

        fixed = evaluate_pressure(T, result.rho_mol_m3, x, m, sigma, epsilon, K)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=3.0e-7)
        @test isapprox(fixed.Ares_J_mol, result.Ares_J_mol; rtol=1.0e-12, atol=1.0e-10)
    end
end

@testset "Thermodynamic derivatives and component ordering" begin
    T, P = 298.15, 8.0e6
    x = [0.25, 0.75]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    K = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")
    @test s.converged
    rho = s.rho_mol_m3
    dt = T * 1.0e-5
    lower = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, K)
    upper = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, K)
    numeric_entropy = -(upper.Ares_J_mol - lower.Ares_J_mol) / (2.0 * dt)
    @test isapprox(s.Sres_J_mol_K, numeric_entropy; rtol=2.0e-7, atol=1.0e-7)
    @test isapprox(s.Hres_J_mol,
                   s.Ares_J_mol + T * s.Sres_J_mol_K + R * T * (s.Z - 1.0);
                   rtol=1.0e-12)

    dr = rho * 1.0e-5
    lower = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, K)
    upper = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, K)
    numeric_Z = 1.0 + rho * (upper.Ares_J_mol - lower.Ares_J_mol) / (2.0 * dr * R * T)
    @test isapprox(s.Z, numeric_Z; rtol=2.0e-8, atol=1.0e-8)
    @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T); atol=1.0e-12)

    reversed = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                              reverse(epsilon), reverse(mass), K, "stable")
    @test reversed.converged
    @test isapprox(reversed.rho_mol_m3, rho; rtol=1.0e-10)
    @test isapprox(reversed.lnphi, reverse(s.lnphi); rtol=1.0e-9, atol=1.0e-10)
end

@testset "Cryogenic branches and bubble equilibrium" begin
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    K = [0.0 0.03; 0.03 0.0]
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, K, "vapor")
    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, K, "liquid")
    @test vapor.converged && liquid.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3

    b = bubble_point(110.0, x, m, sigma, epsilon, mass, K)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=2.0e-15)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.0, b.P_Pa, x, m, sigma, epsilon, mass, K, "liquid")
        v = evaluate_state(110.0, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, K, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi)) < 5.0e-7
    end
end

@testset "Validation, ideal limit, and unsuccessful saturation" begin
    m, sigma, epsilon, mass, K = [1.0], [3.7039], [150.030], [16.0425], zeros(1, 1)
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.9], m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], [1.0, 2.0], sigma, epsilon, K)
    @test_throws ArgumentError evaluate_state(300.0, 1.0, [1.0], m, sigma, epsilon, mass, K, "unknown")
    @test_throws DomainError evaluate_pressure(300.0, 1.0e9, [1.0], m, sigma, epsilon, K)

    dilute = evaluate_state(300.0, 1.0, [1.0], m, sigma, epsilon, mass, K, "stable")
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-6)
    @test isapprox(dilute.rho_mol_m3, 1.0 / (R * 300.0); rtol=1.0e-6)

    unavailable = bubble_point(500.0, [1.0], m, sigma, epsilon, mass, K)
    @test !unavailable.converged
end