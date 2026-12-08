using Test
using TitanPCSAFT

const RG = 8.31446261815324
const FIXTURE = Dict(
    "N2" => (mass = 28.0134, m = 1.2414, sigma = 3.2992, epsilon = 89.223),
    "CH4" => (mass = 16.0425, m = 1.0, sigma = 3.7039, epsilon = 150.030),
    "propane" => (mass = 44.0956, m = 2.0020, sigma = 3.6184, epsilon = 208.110),
    "n-hexane" => (mass = 86.1754, m = 3.0576, sigma = 3.7983, epsilon = 236.770)
)

function fixture_vectors(names)
    f = [FIXTURE[n] for n in names]
    m = [v.m for v in f]
    sigma = [v.sigma for v in f]
    epsilon = [v.epsilon for v in f]
    mass = [v.mass for v in f]
    k = zeros(length(names), length(names))
    if length(names) == 2 && Set(names) == Set(["N2", "CH4"])
        k[1, 2] = k[2, 1] = 0.03
    end
    m, sigma, epsilon, mass, k
end

@testset "Public reference states" begin
    path = joinpath(@__DIR__, "..", "data", "public_reference.csv")
    for line in readlines(path)[2:end]
        f = split(line, ','; keepempty = true)
        id = f[1]
        T = parse(Float64, f[2])
        P = parse(Float64, f[3])
        x1 = parse(Float64, f[4])
        names = isempty(f[6]) ? [f[5]] : [f[5], f[6]]
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        m, sigma, epsilon, mass, k = fixture_vectors(names)
        reference = parse.(Float64, f[7:11])
        @testset "$id" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, reference[1]; rtol = 4e-4, atol = 0.02)
                @test isapprox(s.Z, reference[2]; atol = 8e-5)
                @test isapprox(s.Ares_J_mol, reference[3]; rtol = 5e-4, atol = 0.05)
                @test isapprox(s.Hres_J_mol, reference[4]; rtol = 6e-4, atol = 0.1)
                @test isapprox(s.Sres_J_mol_K, reference[5]; rtol = 1e-3, atol = 0.006)
                pr = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
                @test pr.converged
                @test isapprox(pr.P_Pa, P; rtol = 3e-8)
                @test isapprox(pr.Z, s.Z; rtol = 1e-10, atol = 1e-11)
                @test isapprox(pr.Ares_J_mol, s.Ares_J_mol; rtol = 1e-10, atol = 1e-9)
                @test isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                               s.Ares_J_mol + RG * T * (s.Z - 1.0); atol = 1e-8)
                @test isapprox(s.Hres_J_mol - T * s.Sres_PT_J_mol_K,
                               RG * T * sum(x .* s.lnphi); atol = 1e-8)
            end
        end
    end
end

@testset "Thermodynamic derivatives and ordering" begin
    m, sigma, epsilon, mass, k = fixture_vectors(["N2", "CH4"])
    x = [0.3, 0.7]
    T = 298.15
    s = evaluate_state(T, 8e6, x, m, sigma, epsilon, mass, k, "stable")
    @test s.converged
    if s.converged
        c = s.rho_mol_m3
        h = c * 1e-4
        ap = evaluate_pressure(T, c + h, x, m, sigma, epsilon, k).Ares_J_mol
        am = evaluate_pressure(T, c - h, x, m, sigma, epsilon, k).Ares_J_mol
        z_from_a = 1.0 + c * (ap - am) / (2.0 * h * RG * T)
        @test isapprox(z_from_a, s.Z; rtol = 2e-7, atol = 2e-8)
        ht = T * 1e-4
        atp = evaluate_pressure(T + ht, c, x, m, sigma, epsilon, k).Ares_J_mol /
              (RG * (T + ht))
        atm = evaluate_pressure(T - ht, c, x, m, sigma, epsilon, k).Ares_J_mol /
              (RG * (T - ht))
        h_from_a = RG * T * (-T * (atp - atm) / (2.0 * ht) + s.Z - 1.0)
        @test isapprox(h_from_a, s.Hres_J_mol; rtol = 2e-6, atol = 1e-4)
        reversed = evaluate_state(T, 8e6, reverse(x), reverse(m), reverse(sigma),
                                  reverse(epsilon), reverse(mass), k[end:-1:1, end:-1:1],
                                  "stable")
        @test reversed.converged
        @test isapprox(reversed.rho_mol_m3, c; rtol = 1e-9)
        @test isapprox(reversed.lnphi, reverse(s.lnphi); rtol = 1e-9, atol = 1e-10)
        changed_mass = evaluate_state(T, 8e6, x, m, sigma, epsilon,
                                      2.0 .* mass, k, "stable")
        @test changed_mass.converged
        @test isapprox(changed_mass.rho_mol_m3, c; rtol = 1e-12)
        @test isapprox(changed_mass.rho_mass_kg_m3, 2.0 * s.rho_mass_kg_m3; rtol = 1e-12)
    end
end

@testset "Dilute limit and validation" begin
    m, sigma, epsilon, mass, k = fixture_vectors(["CH4"])
    s = evaluate_state(300.0, 0.01, [1.0], m, sigma, epsilon, mass, k, "vapor")
    @test s.converged
    if s.converged
        @test isapprox(s.Z, 1.0; atol = 1e-8)
        @test maximum(abs, s.lnphi) < 1e-8
        @test abs(s.Ares_J_mol) < 1e-4
        @test abs(s.Hres_J_mol) < 1e-4
    end
    @test_throws ArgumentError evaluate_state(0.0, 1e5, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.8], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, sigma, epsilon, mass, k, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], m, sigma, epsilon, ones(1, 1))
end

@testset "Titan binary bubble equilibrium" begin
    m, sigma, epsilon, mass, k = fixture_vectors(["N2", "CH4"])
    x = [0.2, 0.8]
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, k)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol = 2e-15)
        @test all(v -> v > 0.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        pl = evaluate_pressure(110.0, b.rho_liquid_mol_m3, x, m, sigma, epsilon, k)
        pv = evaluate_pressure(110.0, b.rho_vapor_mol_m3, b.y_vapor, m, sigma, epsilon, k)
        @test isapprox(pl.P_Pa, b.P_Pa; rtol = 3e-8)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol = 3e-8)
        mismatch = log.(x) .+ b.lnphi_liquid .-
                   log.(b.y_vapor) .- b.lnphi_vapor
        @test maximum(abs, mismatch) < 2e-8
    end
    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        @test endpoint.residual < 2e-8
    end
end