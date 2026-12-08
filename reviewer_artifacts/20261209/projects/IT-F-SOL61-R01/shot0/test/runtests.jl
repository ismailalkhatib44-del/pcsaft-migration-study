using Test
using TitanPCSAFT

const RTEST = 8.31446261815324

const COMPONENTS = Dict(
    "N2" => (1.2414, 3.2992, 89.2230, 28.0134),
    "CH4" => (1.0000, 3.7039, 150.0300, 16.0425),
    "propane" => (2.0020, 3.6184, 208.1100, 44.0956),
    "hexane" => (3.0576, 3.7983, 236.7700, 86.1754),
)

function parameters(names)
    m = [COMPONENTS[n][1] for n in names]
    s = [COMPONENTS[n][2] for n in names]
    e = [COMPONENTS[n][3] for n in names]
    mass = [COMPONENTS[n][4] for n in names]
    k = zeros(length(names), length(names))
    if length(names) == 2 && Set(names) == Set(["N2", "CH4"])
        k[1, 2] = k[2, 1] = 0.03
    end
    return m, s, e, mass, k
end

@testset "Frozen public states" begin
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))[2:end]
    @test length(rows) == 20
    for row in rows
        f = split(row, ','; keepempty=true)
        T, P, x1 = parse.(Float64, f[1:3])
        names = isempty(f[5]) ? [String(f[4])] : String.(f[4:5])
        x = length(names) == 1 ? [1.0] : [x1, 1 - x1]
        m, sigma, epsilon, mass, k = parameters(names)
        rho, Z, A, H, S = parse.(Float64, f[6:10])
        result = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @test result.converged
        if result.converged
            # The reference display is rounded and is not an exact oracle.
            @test isapprox(result.rho_mol_m3, rho; rtol=0.005, atol=0.03)
            @test isapprox(result.Z, Z; rtol=0.005, atol=0.00015)
            @test isapprox(result.Ares_J_mol, A; rtol=0.005, atol=0.2)
            @test isapprox(result.Hres_J_mol, H; rtol=0.005, atol=0.3)
            @test isapprox(result.Sres_J_mol_K, S; rtol=0.005, atol=0.015)
            back = evaluate_pressure(T, result.rho_mol_m3, x, m, sigma, epsilon, k)
            @test back.converged
            @test isapprox(back.P_Pa, P; rtol=3e-8, atol=2e-6)
        end
    end
end

@testset "Thermodynamic derivative identities" begin
    m, sigma, epsilon, mass, k = parameters(["N2", "CH4"])
    x, T, P = [0.3, 0.7], 298.15, 8e6
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        dr = rho * 1e-4
        am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, k).Ares_J_mol
        ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, k).Ares_J_mol
        Z_from_A = 1 + rho * (ap - am) / (2 * dr * RTEST * T)
        @test isapprox(s.Z, Z_from_A; rtol=1e-7, atol=1e-8)

        dt = T * 1e-4
        am = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, k).Ares_J_mol
        ap = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, k).Ares_J_mol
        dAdT = (ap - am) / (2 * dt)
        @test isapprox(s.Sres_J_mol_K, -dAdT; rtol=2e-7, atol=1e-7)
        H_from_A = s.Ares_J_mol - T * dAdT + RTEST * T * (s.Z - 1)
        @test isapprox(s.Hres_J_mol, H_from_A; rtol=2e-7, atol=1e-5)
        @test isapprox(s.Sres_PT_J_mol_K,
                       s.Sres_J_mol_K + RTEST * log(s.Z); atol=1e-12)
        @test isapprox(sum(x .* s.lnphi),
                       s.Gres_J_mol / (RTEST * T); atol=1e-11)
        @test isapprox(s.Hres_J_mol - T * s.Sres_PT_J_mol_K,
                       s.Gres_J_mol; atol=1e-8)
    end
end

@testset "Dilute limit and pure consistency" begin
    m, sigma, epsilon, mass, k = parameters(["CH4"])
    zero_density = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, k)
    @test zero_density.converged
    @test zero_density.P_Pa == 0
    @test zero_density.Z == 1
    @test zero_density.Ares_J_mol == 0

    gas = evaluate_state(300.0, 1.0, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test gas.converged
    @test isapprox(gas.rho_mol_m3, 1 / (RTEST * 300); rtol=1e-5)
    @test abs(gas.Z - 1) < 1e-6
    @test maximum(abs.(gas.lnphi)) < 1e-6

    a = evaluate_state(298.15, 1e7, [1.0], m, sigma, epsilon, mass, k, "stable")
    b = evaluate_state(298.15, 1e7, [0.4, 0.6], repeat(m, 2),
                       repeat(sigma, 2), repeat(epsilon, 2),
                       repeat(mass, 2), zeros(2, 2), "stable")
    @test a.converged && b.converged
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-10)
    @test isapprox(a.Ares_J_mol, b.Ares_J_mol; rtol=1e-10)
    @test all(isapprox.(b.lnphi, a.lnphi[1]; atol=1e-10))
end

@testset "Cryogenic phase branches and binary bubble" begin
    m, sigma, epsilon, mass, k = parameters(["N2", "CH4"])
    x = [0.2, 0.8]
    l = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, k, "liquid")
    v = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, k, "vapor")
    @test l.converged && v.converged
    @test l.rho_mol_m3 > v.rho_mol_m3

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, k)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test all(y -> 0 <= y <= 1, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(110.0, bubble.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                           m, sigma, epsilon, mass, k, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(bubble.y_vapor) .- v.lnphi)) < 1e-6
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        lm = evaluate_state(110.0, endpoint.P_Pa, [1.0],
                            [m[2]], [sigma[2]], [epsilon[2]], [mass[2]],
                            zeros(1, 1), "liquid")
        vm = evaluate_state(110.0, endpoint.P_Pa, [1.0],
                            [m[2]], [sigma[2]], [epsilon[2]], [mass[2]],
                            zeros(1, 1), "vapor")
        @test lm.converged && vm.converged
        @test abs(lm.lnphi[1] - vm.lnphi[1]) < 1e-6
    end
end

@testset "Input rejection" begin
    m, sigma, epsilon, mass, k = parameters(["N2", "CH4"])
    @test_throws ArgumentError evaluate_state(
        0.0, 1e5, [0.2, 0.8], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        90.0, -1.0, [0.2, 0.8], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_pressure(
        90.0, 1.0, [0.2, 0.7], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(
        90.0, 1.0, [-0.1, 1.1], m, sigma, epsilon, k)
    @test_throws DimensionMismatch evaluate_pressure(
        90.0, 1.0, [0.2, 0.8], [1.0], sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(
        90.0, 1.0, [0.2, 0.8], m, sigma, epsilon, [0.0 0.03; 0.02 0.0])
    @test_throws DomainError evaluate_pressure(
        90.0, 1e8, [0.2, 0.8], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_state(
        90.0, 1e5, [0.2, 0.8], m, sigma, epsilon, mass, k, "unknown")
end