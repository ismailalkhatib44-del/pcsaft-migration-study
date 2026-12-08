using Test
using FrozenPCSAFT
using LinearAlgebra

# Public fixtures only. The implementation does not read this file or these rows.
const PARAMETERS = [
    (M=28.0134, m=1.2414, s=3.2992, e=89.223),
    (M=16.0425, m=1.0000, s=3.7039, e=150.030),
    (M=44.0956, m=2.0020, s=3.6184, e=208.110),
    (M=86.1754, m=3.0576, s=3.7983, e=236.770)
]

function parameters(ids)
    return ([PARAMETERS[i].m for i in ids],
            [PARAMETERS[i].s for i in ids],
            [PARAMETERS[i].e for i in ids],
            [PARAMETERS[i].M for i in ids])
end

@testset "Public rounded reference states" begin
    rows = readlines(joinpath(@__DIR__, "public_states.csv"))
    for row in rows[2:end]
        cells = split(row, ',')
        id = cells[1]
        T = parse(Float64, cells[2])
        P = parse(Float64, cells[3])
        i1 = parse(Int, cells[4])
        i2 = parse(Int, cells[5])
        x1 = parse(Float64, cells[6])
        k = parse(Float64, cells[7])
        expected = parse.(Float64, cells[8:12])
        ids = i2 == 0 ? [i1] : [i1, i2]
        x = i2 == 0 ? [1.0] : [x1, 1.0 - x1]
        m, s, e, M = parameters(ids)
        K = i2 == 0 ? zeros(1, 1) : [0.0 k; k 0.0]
        @testset "$id" begin
            state = evaluate_state(T, P, x, m, s, e, M, K, "stable")
            @test state.converged
            if state.converged
                @test isapprox(state.rho_mol_m3, expected[1]; rtol=0.003, atol=0.02)
                @test isapprox(state.Z, expected[2]; rtol=0.003, atol=6e-5)
                @test isapprox(state.Ares_J_mol, expected[3]; rtol=0.005, atol=0.03)
                @test isapprox(state.Hres_J_mol, expected[4]; rtol=0.005, atol=0.05)
                @test isapprox(state.Sres_J_mol_K, expected[5]; rtol=0.01, atol=0.003)
                fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, s, e, K)
                @test fixed.converged
                @test isapprox(fixed.P_Pa, P; rtol=3e-8)
                @test isapprox(fixed.Z, state.Z; rtol=1e-10, atol=1e-11)
                @test isapprox(dot(x, state.lnphi),
                               state.Gres_J_mol / (R * T); atol=2e-11)
                @test isapprox(state.Hres_J_mol - T * state.Sres_TP_J_mol_K,
                               state.Gres_J_mol; rtol=1e-10, atol=1e-8)
            end
        end
    end
end

@testset "Limits and derivative consistency" begin
    m, s, e, M = parameters([2])
    K = zeros(1, 1)
    zero_state = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, K)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1e-5, [1.0], m, s, e, K)
    @test dilute.converged
    @test abs(dilute.Z - 1.0) < 1e-8

    # Epsilon = 0 gives a temperature-independent hard-sphere reference.
    eta = 0.2
    diameter = 0.88 * 3.7
    rho = 6.0 * eta / (pi * N_A * 1e-30 * diameter^3)
    hs = evaluate_pressure(300.0, rho, [1.0], [1.0], [3.7], [0.0], K)
    Zcs = (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3
    acs = (4.0 * eta - 3.0 * eta^2) / (1.0 - eta)^2
    @test hs.converged
    @test isapprox(hs.Z, Zcs; rtol=2e-12)
    @test isapprox(hs.Ares_J_mol / (R * 300.0), acs; rtol=2e-12)

    state = evaluate_state(300.0, 5e6, [1.0], m, s, e, M, K, "stable")
    @test state.converged
    if state.converged
        delta = 0.001
        plus = evaluate_pressure(300.0 + delta, state.rho_mol_m3, [1.0], m, s, e, K)
        minus = evaluate_pressure(300.0 - delta, state.rho_mol_m3, [1.0], m, s, e, K)
        da = (plus.Ares_J_mol / (R * (300.0 + delta)) -
              minus.Ares_J_mol / (R * (300.0 - delta))) / (2.0 * delta)
        H = R * 300.0 * (state.Z - 1.0 - 300.0 * da)
        @test isapprox(H, state.Hres_J_mol; rtol=2e-7, atol=1e-5)
    end
end

@testset "Component permutation and mass independence" begin
    m, s, e, M = parameters([1, 2])
    x = [0.3, 0.7]
    K = [0.0 0.03; 0.03 0.0]
    a = evaluate_state(298.15, 8e6, x, m, s, e, M, K, "stable")
    b = evaluate_state(298.15, 8e6, reverse(x), reverse(m), reverse(s),
                       reverse(e), reverse(M), K[end:-1:1, end:-1:1], "stable")
    c = evaluate_state(298.15, 8e6, x, m, s, e, 2.0 .* M, K, "stable")
    @test a.converged && b.converged && c.converged
    if a.converged && b.converged && c.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-10)
        @test isapprox(a.Hres_J_mol, b.Hres_J_mol; rtol=1e-10)
        @test isapprox(a.lnphi, reverse(b.lnphi); rtol=1e-10, atol=1e-11)
        @test isapprox(a.rho_mol_m3, c.rho_mol_m3; rtol=1e-12)
        @test isapprox(c.rho_mass_kg_m3, 2.0 * a.rho_mass_kg_m3; rtol=1e-12)
    end

    below_one = evaluate_pressure(300.0, 1000.0, [1.0],
                                  [0.9285], [3.4784], [122.23], zeros(1, 1))
    @test below_one.converged
end

@testset "Saturation and binary bubble closure" begin
    m, s, e, M = parameters([2])
    pure = bubble_point(150.0, [1.0], m, s, e, M, zeros(1, 1))
    @test pure.converged
    if pure.converged
        @test pure.rho_liquid_mol_m3 > pure.rho_vapor_mol_m3
        @test pure.equilibrium_residual < 2e-7
        liquid = evaluate_state(150.0, pure.P_Pa, [1.0], m, s, e, M,
                                zeros(1, 1), "liquid")
        vapor = evaluate_state(150.0, pure.P_Pa, [1.0], m, s, e, M,
                               zeros(1, 1), "vapor")
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            @test abs(liquid.lnphi[1] - vapor.lnphi[1]) < 3e-7
        end
    end

    mb, sb, eb, Mb = parameters([3, 4])
    x = [0.4, 0.6]
    K = zeros(2, 2)
    bubble = bubble_point(300.0, x, mb, sb, eb, Mb, K)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=2e-14)
        @test all(t -> t > 0.0, bubble.y_vapor)
        @test bubble.equilibrium_residual <= 2e-7
        pl = evaluate_pressure(300.0, bubble.rho_liquid_mol_m3, x, mb, sb, eb, K)
        pv = evaluate_pressure(300.0, bubble.rho_vapor_mol_m3,
                               bubble.y_vapor, mb, sb, eb, K)
        @test isapprox(pl.P_Pa, bubble.P_Pa; rtol=3e-8)
        @test isapprox(pv.P_Pa, bubble.P_Pa; rtol=3e-8)
        @test pl.mechanically_stable && pv.mechanically_stable
    end

    me, se, ee, Me = parameters([2, 3])
    endpoint = bubble_point(150.0, [1.0, 0.0], me, se, ee, Me, zeros(2, 2))
    @test endpoint.converged
    if endpoint.converged && pure.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test isapprox(endpoint.P_Pa, pure.P_Pa; rtol=1e-8)
    end
    above_critical = bubble_point(300.0, [1.0], m, s, e, M, zeros(1, 1))
    @test !above_critical.converged
end

@testset "Input rejection" begin
    m, s, e, M = parameters([1, 2])
    K = zeros(2, 2)
    @test_throws ArgumentError evaluate_state(0.0, 1e5, [0.5, 0.5], m, s, e, M, K, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [0.5, 0.5], m, s, e, M, K, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.5, 0.5], m, s, e, M, K, "plasma")
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [0.5, 0.5], m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [-0.1, 1.1], m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.2, 0.2], m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5, 0.5], m[1:1], s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5, 0.5], m, s, e,
                                                 [0.0 0.03; 0.02 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 1e9, [0.5, 0.5], m, s, e, K)
end