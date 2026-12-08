using Test
include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

# Validation-only component parameters from the supplied frozen packet.
const COMPONENTS = Dict(
    "N2" => (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    "CH4" => (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    "propane" => (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    "n-hexane" => (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770))

function parameters(names)
    p = [COMPONENTS[name] for name in names]
    m = [v.m for v in p]
    sigma = [v.sigma for v in p]
    epsilon = [v.epsilon for v in p]
    mass = [v.mass for v in p]
    kij = zeros(length(names), length(names))
    if length(names) == 2 && Set(names) == Set(["N2", "CH4"])
        kij[1, 2] = kij[2, 1] = 0.03
    end
    return m, sigma, epsilon, mass, kij
end

@testset "Public frozen reference rows" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    @test length(lines) == 21
    for line in lines[2:end]
        row = split(line, ','; keepempty=true)
        identifier = row[1]
        T = parse(Float64, row[2])
        P = parse(Float64, row[3])
        names = isempty(row[5]) ? [row[4]] : [row[4], row[5]]
        x1 = parse(Float64, row[6])
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        m, sigma, epsilon, mass, kij = parameters(names)
        expected = parse.(Float64, row[7:11])
        @testset "$identifier" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, expected[1]; rtol=2.0e-4, atol=0.02)
                @test isapprox(s.Z, expected[2]; rtol=1.0e-4, atol=1.0e-4)
                @test isapprox(s.Ares_J_mol, expected[3]; rtol=2.0e-4, atol=0.2)
                @test isapprox(s.Hres_J_mol, expected[4]; rtol=3.0e-4, atol=0.5)
                @test isapprox(s.Sres_J_mol_K, expected[5]; rtol=5.0e-4, atol=0.002)
                p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test p.converged
                @test isapprox(p.P_Pa, P; rtol=1.0e-8)
                @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol=1.0e-10, atol=1.0e-9)
                @test isapprox(
                    s.Hres_J_mol,
                    s.Ares_J_mol + R * T * (s.Z - 1.0) + T * s.Sres_J_mol_K;
                    rtol=1.0e-12, atol=1.0e-9)
            end
        end
    end
end

@testset "Independent identities and component ordering" begin
    m, sigma, epsilon, mass, kij = parameters(["N2", "CH4"])
    x = [0.31, 0.69]
    T, rho = 298.15, 2200.0
    p = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    @test p.converged
    s = evaluate_state(T, p.P_Pa, x, m, sigma, epsilon, mass, kij, "stable")
    @test s.converged
    if s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=1.0e-8)
        xx, model = PCSAFT._model(x, m, sigma, epsilon, kij)
        da_drho = PCSAFT._at_density(T, PCSAFT._D(rho, 1.0), xx, model).a.d
        @test isapprox(p.Z, 1.0 + rho * da_drho; rtol=1.0e-10, atol=1.0e-10)

        h = T * 1.0e-5
        lower = evaluate_pressure(T - h, rho, x, m, sigma, epsilon, kij)
        upper = evaluate_pressure(T + h, rho, x, m, sigma, epsilon, kij)
        da_dT = (upper.Ares_J_mol / (R * (T + h)) -
                 lower.Ares_J_mol / (R * (T - h))) / (2.0 * h)
        hcheck = R * T * (-T * da_dT + p.Z - 1.0)
        @test isapprox(s.Hres_J_mol, hcheck; rtol=1.0e-7, atol=1.0e-5)
        @test isapprox(sum(x .* s.lnphi),
                       s.Ares_J_mol / (R * T) + s.Z - 1.0 - log(s.Z);
                       rtol=1.0e-10, atol=1.0e-10)
        @test isapprox(s.Sres_PT_J_mol_K - s.Sres_J_mol_K,
                       R * log(s.Z); rtol=1.0e-12, atol=1.0e-12)

        order = [2, 1]
        permuted = evaluate_state(T, p.P_Pa, x[order], m[order], sigma[order],
                                  epsilon[order], mass[order], kij[order, order],
                                  "stable")
        @test permuted.converged
        @test isapprox(permuted.rho_mol_m3, s.rho_mol_m3; rtol=1.0e-9)
        @test isapprox(permuted.lnphi, s.lnphi[order]; rtol=1.0e-9, atol=1.0e-10)
    end
end

@testset "Dilute limit and validation" begin
    m, sigma, epsilon, mass, kij = parameters(["CH4"])
    p0 = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, kij)
    @test p0.converged
    @test p0.P_Pa == 0.0
    @test p0.Z == 1.0
    @test p0.Ares_J_mol == 0.0
    s = evaluate_state(300.0, 1.0e-3, [1.0], m, sigma, epsilon, mass, kij, "vapor")
    @test s.converged
    if s.converged
        @test isapprox(s.Z, 1.0; atol=1.0e-8)
        @test maximum(abs, s.lnphi) < 1.0e-8
        @test isapprox(s.rho_mol_m3, 1.0e-3 / (R * 300.0); rtol=1.0e-7)
    end
    @test_throws ArgumentError evaluate_state(0.0, 1.0e5, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [0.9], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m, sigma, epsilon, mass, kij, "unknown")
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, [1.0], [1.0, 2.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], m, sigma, epsilon, reshape([0.1], 1, 1))
    @test_throws DimensionMismatch bubble_point(110.0, [1.0], m, sigma, epsilon, mass, kij)
end

@testset "Subcritical roots and bubble equilibrium" begin
    m, sigma, epsilon, mass, kij = parameters(["CH4"])
    liquid = evaluate_state(110.0, 1.0e5, [1.0], m, sigma, epsilon, mass, kij, "liquid")
    vapor = evaluate_state(110.0, 1.0e5, [1.0], m, sigma, epsilon, mass, kij, "vapor")
    stable = evaluate_state(110.0, 1.0e5, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test liquid.converged && vapor.converged && stable.converged
    if liquid.converged && vapor.converged && stable.converged
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
        gL = liquid.Ares_J_mol / (R * 110.0) + liquid.Z - 1.0 - log(liquid.Z)
        gV = vapor.Ares_J_mol / (R * 110.0) + vapor.Z - 1.0 - log(vapor.Z)
        expected_rho = gL <= gV ? liquid.rho_mol_m3 : vapor.rho_mol_m3
        @test isapprox(stable.rho_mol_m3, expected_rho; rtol=1.0e-8)
    end

    m, sigma, epsilon, mass, kij = parameters(["N2", "CH4"])
    x = [0.2, 0.8]
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test all(t -> 0.0 < t < 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(110.0, bubble.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor, m, sigma, epsilon, mass, kij, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            closure = log.(x) .+ l.lnphi .- log.(bubble.y_vapor) .- v.lnphi
            @test maximum(abs, closure) < 1.0e-6
            @test isapprox(l.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1.0e-8)
            @test isapprox(v.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1.0e-8)
        end
    end
    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end