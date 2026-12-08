using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

# Compound names occur only in validation fixtures, never in the EOS.
const PARAMETERS = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

@testset "Frozen public states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    @test length(lines) == 21
    for line in lines[2:end]
        row = split(strip(line), ','; keepempty=true)
        names = isempty(row[6]) ? [row[5]] : [row[5], row[6]]
        parameters = [PARAMETERS[name] for name in names]
        m = [p.m for p in parameters]
        sigma = [p.sigma for p in parameters]
        epsilon = [p.epsilon for p in parameters]
        mass = [p.mass for p in parameters]
        n = length(names)
        x1 = parse(Float64, row[4])
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = kij[2, 1] = parse(Float64, row[7])
        end
        T = parse(Float64, row[2])
        P = parse(Float64, row[3])
        @testset "$(row[1])" begin
            state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test state.converged
            if state.converged
                # Public values are rounded displays from another implementation.
                @test isapprox(state.rho_mol_m3, parse(Float64, row[8]);
                               rtol=4.0e-4, atol=0.03)
                @test isapprox(state.Z, parse(Float64, row[9]); atol=1.5e-4, rtol=0.0)
                @test isapprox(state.Ares_J_mol, parse(Float64, row[10]);
                               rtol=2.0e-3, atol=0.05)
                @test isapprox(state.Hres_J_mol, parse(Float64, row[11]);
                               rtol=2.0e-3, atol=0.15)
                @test isapprox(state.Sres_J_mol_K, parse(Float64, row[12]);
                               rtol=2.0e-3, atol=0.02)
                fixed = evaluate_pressure(T, state.rho_mol_m3, x, m,
                                          sigma, epsilon, kij)
                @test fixed.converged
                @test isapprox(fixed.P_Pa, P; rtol=3.0e-8)
                @test isapprox(fixed.Z, state.Z; rtol=2.0e-12)
                @test isapprox(sum(x .* state.lnphi), state.Gres_J_mol / (R * T);
                               atol=2.0e-11, rtol=2.0e-11)
                @test isapprox(state.Hres_J_mol,
                               state.Ares_J_mol + T * state.Sres_J_mol_K +
                               R * T * (state.Z - 1.0);
                               atol=1.0e-8, rtol=1.0e-11)
                @test isapprox(state.Sres_PT_J_mol_K,
                               state.Sres_J_mol_K + R * log(state.Z);
                               atol=1.0e-12)
            end
        end
    end
end

@testset "Limits, derivatives, and component order" begin
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.3, 0.7]
    T, P = 298.15, 8.0e6
    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    @test state.converged
    if state.converged
        rho = state.rho_mol_m3
        reduced(t, r) = evaluate_pressure(t, r, x, m, sigma, epsilon, kij).Ares_J_mol / (R * t)
        hr = rho * 2.0e-5
        ht = 1.0e-3
        arho = (reduced(T, rho + hr) - reduced(T, rho - hr)) / (2.0 * hr)
        at = (reduced(T + ht, rho) - reduced(T - ht, rho)) / (2.0 * ht)
        @test isapprox(state.Z, 1.0 + rho * arho; rtol=2.0e-7, atol=1.0e-8)
        @test isapprox(state.Hres_J_mol,
                       R * T * (-T * at + state.Z - 1.0);
                       rtol=2.0e-7, atol=1.0e-3)
        @test isapprox(state.Sres_J_mol_K,
                       -R * (reduced(T, rho) + T * at);
                       rtol=2.0e-7, atol=1.0e-5)
        reversed = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                                  reverse(epsilon), reverse(mass),
                                  kij[[2, 1], [2, 1]], "stable")
        @test reversed.converged
        @test isapprox(reversed.rho_mol_m3, rho; rtol=1.0e-9)
        @test isapprox(reversed.Hres_J_mol, state.Hres_J_mol; rtol=1.0e-10)
        @test all(isapprox.(reversed.lnphi, reverse(state.lnphi);
                            rtol=1.0e-9, atol=1.0e-10))
    end

    zero_state = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_pressure(T, 1.0e-7, x, m, sigma, epsilon, kij)
    @test isapprox(dilute.Z, 1.0; atol=1.0e-10)

    endpoint = evaluate_state(T, 1.0e6, [0.0, 1.0], m, sigma, epsilon,
                              mass, kij, "stable")
    pure = evaluate_state(T, 1.0e6, [1.0], [m[2]], [sigma[2]], [epsilon[2]],
                          [mass[2]], zeros(1, 1), "stable")
    @test endpoint.converged && pure.converged
    if endpoint.converged && pure.converged
        @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-10)
        @test isapprox(endpoint.lnphi[2], pure.lnphi[1]; atol=1.0e-10)
    end
end

@testset "Bubble equilibrium" begin
    T = 298.15
    x = [0.5, 0.5]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    bubble = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test all(v -> 0.0 <= v <= 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(T, bubble.P_Pa, x, m, sigma, epsilon,
                                mass, kij, "liquid")
        vapor = evaluate_state(T, bubble.P_Pa, bubble.y_vapor, m, sigma,
                               epsilon, mass, kij, "vapor")
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            residual = log.(x) .+ liquid.lnphi .-
                       log.(bubble.y_vapor) .- vapor.lnphi
            @test maximum(abs.(residual)) < 5.0e-7
            @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1.0e-7)
            @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1.0e-7)
        end
    end

    m2 = [1.0, 2.0020]
    s2 = [3.7039, 3.6184]
    e2 = [150.030, 208.110]
    M2 = [16.0425, 44.0956]
    endpoint = bubble_point(150.0, [1.0, 0.0], m2, s2, e2, M2, zeros(2, 2))
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        @test abs(endpoint.lnphi_liquid[1] - endpoint.lnphi_vapor[1]) < 2.0e-7
    end
    no_saturation = bubble_point(400.0, [1.0], [1.0], [3.7039], [150.030],
                                 [16.0425], zeros(1, 1))
    @test !no_saturation.converged
end

@testset "Input rejection" begin
    m = [1.0]
    s = [3.7039]
    e = [150.030]
    M = [16.0425]
    k = zeros(1, 1)
    @test_throws ArgumentError evaluate_state(0.0, 1.0e5, [1.0], m, s, e, M, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0], m, s, e, M, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [0.5], m, s, e, M, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m, s, e, M, k, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], m, s, e, zeros(2, 2))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], [-1.0], s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [NaN], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
                                                [1.0, 1.0], [3.7, 3.7],
                                                [150.0, 150.0], [0.0 0.1; 0.2 0.0])
    @test_throws DomainError evaluate_pressure(300.0, 1.0e8, [1.0], m, s, e, k)
end