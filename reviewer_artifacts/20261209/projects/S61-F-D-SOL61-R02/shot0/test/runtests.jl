using Test
using LinearAlgebra

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

const RG = 8.31446261815324
const NA = 6.02214076e23

# These explicit fixtures belong only to validation, not to the EOS.
const FIXTURES = Dict(
    "N2" => (28.0134, 1.2414, 3.2992, 89.223),
    "CH4" => (16.0425, 1.0000, 3.7039, 150.030),
    "propane" => (44.0956, 2.0020, 3.6184, 208.110),
    "hexane" => (86.1754, 3.0576, 3.7983, 236.770)
)

@testset "Supplied public reference" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        isempty(strip(line)) && continue
        fields = split(line, ','; keepempty=true)
        case_id = fields[1]
        T = parse(Float64, fields[2])
        P = parse(Float64, fields[3])
        x1 = parse(Float64, fields[4])
        names = isempty(fields[6]) ? [fields[5]] : [fields[5], fields[6]]
        parameters = [FIXTURES[name] for name in names]
        mass = [a[1] for a in parameters]
        m = [a[2] for a in parameters]
        sigma = [a[3] for a in parameters]
        epsilon = [a[4] for a in parameters]
        n = length(names)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = parse(Float64, fields[7])
            kij[2, 1] = kij[1, 2]
        end
        expected_rho = parse(Float64, fields[8])
        expected_mass = parse(Float64, fields[9])
        expected_Z = parse(Float64, fields[10])
        expected_A = parse(Float64, fields[11])
        expected_H = parse(Float64, fields[12])
        expected_S = parse(Float64, fields[13])

        @testset "$case_id" begin
            result = evaluate_state(T, P, x, m, sigma, epsilon,
                                    mass, kij, "stable")
            @test result.converged
            @test isapprox(result.rho_mol_m3, expected_rho; rtol=5.0e-4)
            @test isapprox(result.rho_mass_kg_m3, expected_mass;
                           rtol=5.0e-4, atol=0.015)
            @test isapprox(result.Z, expected_Z; atol=2.0e-4, rtol=0.0)
            @test isapprox(result.Ares_J_mol, expected_A;
                           rtol=8.0e-4, atol=0.10)
            @test isapprox(result.Hres_J_mol, expected_H;
                           rtol=1.0e-3, atol=0.60)
            @test isapprox(result.Sres_J_mol_K, expected_S;
                           rtol=1.0e-3, atol=0.005)
            if result.converged
                fixed = evaluate_pressure(T, result.rho_mol_m3,
                                          x, m, sigma, epsilon, kij)
                @test fixed.converged
                @test isapprox(fixed.P_Pa, P; rtol=3.0e-8, atol=1.0e-7)
                @test isapprox(fixed.Z, result.Z; rtol=1.0e-12)
                @test isapprox(fixed.Ares_J_mol, result.Ares_J_mol;
                               rtol=1.0e-12)
                @test isapprox(
                    result.Sres_P_J_mol_K - result.Sres_J_mol_K,
                    RG * log(result.Z); atol=1.0e-11)
                @test isapprox(dot(x, result.lnphi),
                    result.Gres_J_mol / (RG * T); atol=1.0e-10)
            end
        end
    end
end

@testset "Dilute limit and hard-sphere reduction" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.030]
    k = zeros(1, 1)
    zero_state = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, k)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_state(300.0, 0.10, [1.0], m, sigma, epsilon,
                            [16.0425], k, "vapor")
    @test dilute.converged
    @test isapprox(dilute.rho_mol_m3, 0.10 / (RG * 300.0); rtol=1.0e-6)
    @test abs(dilute.Z - 1.0) < 1.0e-6
    @test abs(dilute.lnphi[1]) < 1.0e-6

    T = 300.0
    eta = 0.20
    tiny_epsilon = [1.0e-10]
    ds = 3.7 * (1.0 - 0.12 * exp(-3.0 * tiny_epsilon[1] / T))
    rho = 6.0 * eta / (pi * NA * 1.0e-30 * ds^3)
    hard = evaluate_pressure(T, rho, [1.0], [1.0], [3.7],
                             tiny_epsilon, zeros(1, 1))
    expected_a = (4.0 * eta - 3.0 * eta^2) / (1.0 - eta)^2
    expected_Z = 1.0 + (4.0 * eta - 2.0 * eta^2) / (1.0 - eta)^3
    @test hard.converged
    @test isapprox(hard.Ares_J_mol / (RG * T), expected_a; atol=1.0e-10)
    @test isapprox(hard.Z, expected_Z; atol=1.0e-10)
end

@testset "Independent thermodynamic differences" begin
    T = 330.0
    rho = 1200.0
    x = [0.35, 0.65]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    kij = [0.0 0.01; 0.01 0.0]

    function reduced_a(temperature, density, composition=x)
        q = evaluate_pressure(temperature, density, composition,
                              m, sigma, epsilon, kij)
        @test q.converged
        return q.Ares_J_mol / (RG * temperature)
    end

    fixed = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    hrho = 0.01
    a_rho = (reduced_a(T, rho + hrho) -
             reduced_a(T, rho - hrho)) / (2.0 * hrho)
    @test isapprox(fixed.Z, 1.0 + rho * a_rho; atol=2.0e-7)

    @test fixed.P_Pa > 0.0
    state = evaluate_state(T, fixed.P_Pa, x, m, sigma, epsilon,
                           mass, kij, "vapor")
    @test state.converged
    if state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=1.0e-7)
        hT = 0.01
        aT = (reduced_a(T + hT, rho) -
              reduced_a(T - hT, rho)) / (2.0 * hT)
        a = reduced_a(T, rho)
        expected_H = RG * T * (-T * aT + fixed.Z - 1.0)
        expected_S = -RG * (a + T * aT)
        @test isapprox(state.Hres_J_mol, expected_H; rtol=2.0e-6, atol=1.0e-3)
        @test isapprox(state.Sres_J_mol_K, expected_S; atol=1.0e-5)

        # Differentiate extensive residual Helmholtz energy at fixed volume.
        amounts = rho .* x
        hN = 1.0e-3
        for i in 1:2
            plus = copy(amounts)
            minus = copy(amounts)
            plus[i] += hN
            minus[i] -= hN
            Nplus = sum(plus)
            Nminus = sum(minus)
            ap = Nplus * reduced_a(T, Nplus, plus ./ Nplus)
            am = Nminus * reduced_a(T, Nminus, minus ./ Nminus)
            chemical_difference = (ap - am) / (2.0 * hN)
            @test isapprox(chemical_difference,
                           state.lnphi[i] + log(state.Z); atol=2.0e-6)
        end
    end
end

@testset "Component ordering and phase requests" begin
    T = 298.15
    P = 8.0e6
    x = [0.25, 0.75]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    a = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    b = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                       reverse(epsilon), reverse(mass), kij[[2, 1], [2, 1]],
                       "stable")
    @test a.converged && b.converged
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(a.Hres_J_mol, b.Hres_J_mol; rtol=1.0e-10)
    @test isapprox(a.lnphi, reverse(b.lnphi); rtol=1.0e-10, atol=1.0e-10)
    vapor = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "vapor")
    liquid = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "liquid")
    @test vapor.converged && liquid.converged
    @test vapor.rho_mol_m3 <= liquid.rho_mol_m3
end

@testset "Coexistence equations" begin
    methane = bubble_point(150.0, [1.0], [1.0], [3.7039],
                            [150.030], [16.0425], zeros(1, 1))
    @test methane.converged
    if methane.converged
        @test methane.P_Pa > 0.0
        @test methane.rho_liquid_mol_m3 > methane.rho_vapor_mol_m3
        L = evaluate_state(150.0, methane.P_Pa, [1.0], [1.0], [3.7039],
                           [150.030], [16.0425], zeros(1, 1), "liquid")
        V = evaluate_state(150.0, methane.P_Pa, [1.0], [1.0], [3.7039],
                           [150.030], [16.0425], zeros(1, 1), "vapor")
        @test L.converged && V.converged
        @test isapprox(L.lnphi[1], V.lnphi[1]; atol=2.0e-6)
    end

    T = 330.0
    x = [0.4, 0.6]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    bubble = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-12)
        @test all(a -> a > 0.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        L = evaluate_state(T, bubble.P_Pa, x, m, sigma, epsilon,
                           mass, kij, "liquid")
        V = evaluate_state(T, bubble.P_Pa, bubble.y_vapor,
                           m, sigma, epsilon, mass, kij, "vapor")
        @test L.converged && V.converged
        @test isapprox(log.(x) + L.lnphi,
                       log.(bubble.y_vapor) + V.lnphi; atol=2.0e-5)
        @test isapprox(L.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=2.0e-5)
        @test isapprox(V.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=2.0e-5)

        swapped = bubble_point(T, reverse(x), reverse(m), reverse(sigma),
                                reverse(epsilon), reverse(mass), kij)
        @test swapped.converged
        if swapped.converged
            @test isapprox(swapped.P_Pa, bubble.P_Pa; rtol=5.0e-5)
            @test isapprox(reverse(swapped.y_vapor), bubble.y_vapor;
                           atol=2.0e-5)
        end
    end

    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        pure = bubble_point(T, [1.0], m[1:1], sigma[1:1], epsilon[1:1],
                            mass[1:1], zeros(1, 1))
        @test pure.converged
        @test isapprox(endpoint.P_Pa, pure.P_Pa; rtol=1.0e-10)
    end
end

@testset "Input validation" begin
    args = ([1.0], [1.0], [3.7039], [150.030], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, args...)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, args...)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.4], [1.0], [3.7039], [150.030], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], [1.0, 2.0], [3.7039], [150.030], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 2.0], [3.7, 3.6],
        [150.0, 208.0], [0.0 0.03; 0.04 0.0])
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], [1.0], [3.7], [150.0], ones(1, 1))
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0], [16.0],
        zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [1.0], [1.0], [3.7], [150.0], [16.0],
        zeros(1, 1), "unknown")
    @test_throws ArgumentError bubble_point(
        300.0, [1.0], [1.0], [3.7], [150.0], [-16.0], zeros(1, 1))
    @test_throws DomainError evaluate_pressure(
        300.0, 1.0e8, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
end