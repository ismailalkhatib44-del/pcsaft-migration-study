using Test
using TitanPCSAFT

const PC = TitanPCSAFT

const nitrogen = (1.2414, 3.2992, 89.223, 28.0134)
const methane = (1.0000, 3.7039, 150.030, 16.0425)
const propane = (2.0020, 3.6184, 208.110, 44.0956)
const hexane = (3.0576, 3.7983, 236.770, 86.1754)

function parameters(components)
    return ([c[1] for c in components],
            [c[2] for c in components],
            [c[3] for c in components],
            [c[4] for c in components])
end

function check_reference(T, pressure_bar, x, components, k, expected)
    m, s, E, M = parameters(components)
    K = length(x) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
    P = pressure_bar * 1.0e5
    state = evaluate_state(T, P, x, m, s, E, M, K, "stable")
    rho, Z, A, H, S = expected
    @test state.converged
    @test isapprox(state.rho_mol_m3, rho; rtol=5.0e-4, atol=0.012)
    @test isapprox(state.Z, Z; rtol=5.0e-4, atol=0.0001)
    @test isapprox(state.Ares_J_mol, A; rtol=8.0e-4, atol=0.015)
    @test isapprox(state.Hres_J_mol, H; rtol=8.0e-4, atol=0.025)
    @test isapprox(state.Sres_J_mol_K, S; rtol=8.0e-4, atol=0.001)
    back = evaluate_pressure(T, state.rho_mol_m3, x, m, s, E, K)
    @test isapprox(back.P_Pa, P; rtol=1.0e-9)
    @test isapprox(back.Ares_J_mol, state.Ares_J_mol; rtol=1.0e-11)
    @test isapprox(state.Hres_J_mol - T * state.Sres_TP_J_mol_K,
                   state.Gres_J_mol; rtol=1.0e-10, atol=1.0e-10)
    @test isapprox(sum(x .* state.lnphi) * PC.R * T,
                   state.Gres_J_mol; rtol=1.0e-10, atol=1.0e-10)
end

@testset "Supplied pure-fluid reference states" begin
    cases = (
        (298.15, nitrogen,
         (404.64, 0.9969, -7.9182, -68.22, -0.1768),
         (4062.73, 0.9929, -50.5755, -608.18, -1.8113)),
        (298.15, methane,
         (411.07, 0.9813, -46.8815, -163.74, -0.2367),
         (4815.90, 0.8376, -478.8895, -1693.05, -2.7223)),
        (423.15, propane,
         (301.06, 0.9441, -199.8159, -615.21, -0.5170),
         (5864.61, 0.4847, -2836.5004, -8681.56, -9.5284)),
        (548.15, hexane,
         (243.31, 0.9018, -462.6493, -1444.48, -0.9745),
         (4475.52, 0.4903, -5208.2323, -17111.90, -17.4778))
    )
    for (T, component, low, high) in cases
        check_reference(T, 10.0, [1.0], (component,), 0.0, low)
        check_reference(T, 100.0, [1.0], (component,), 0.0, high)
    end
end

@testset "Supplied binary reference states" begin
    cases = (
        (298.15, (nitrogen, methane), 0.03, (
            (822.09, 0.9814, -47.8709, -216.35, -0.4103),
            (3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
            (3431.49, 0.9405, -177.2957, -837.18, -1.7182),
            (3333.73, 0.9680, -103.8937, -651.16, -1.5698))),
        (423.15, (methane, propane), 0.0, (
            (596.37, 0.9532, -169.1060, -580.44, -0.5830),
            (3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
            (2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
            (2483.84, 0.9155, -339.8320, -1374.14, -1.7414))),
        (548.15, (propane, hexane), 0.0, (
            (491.64, 0.8926, -512.7661, -1676.75, -1.2304),
            (3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
            (2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
            (2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)))
    )
    conditions = ((20.0, 0.5), (80.0, 0.25), (80.0, 0.5), (80.0, 0.75))
    for (T, components, k, rows) in cases
        for (condition, row) in zip(conditions, rows)
            P, x1 = condition
            check_reference(T, P, [x1, 1.0 - x1], components, k, row)
        end
    end
end

@testset "Density derivative and caloric identities" begin
    m, s, E, M = parameters((nitrogen, methane))
    K = [0.0 0.03; 0.03 0.0]
    x = [0.37, 0.63]
    T = 175.0
    rho = 3000.0
    step = 1.0e-5
    center = evaluate_pressure(T, rho, x, m, s, E, K)
    plus = evaluate_pressure(T, rho * (1.0 + step), x, m, s, E, K)
    minus = evaluate_pressure(T, rho * (1.0 - step), x, m, s, E, K)
    zr = (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * step * PC.R * T)
    @test isapprox(center.Z - 1.0, zr; rtol=1.0e-7)

    state = evaluate_state(T, center.P_Pa, x, m, s, E, M, K, "vapor")
    r = state.rho_mol_m3
    ap = evaluate_pressure(T * (1.0 + step), r, x, m, s, E, K)
    am = evaluate_pressure(T * (1.0 - step), r, x, m, s, E, K)
    sv = -(ap.Ares_J_mol - am.Ares_J_mol) / (2.0 * step * T)
    @test isapprox(sv, state.Sres_J_mol_K; rtol=1.0e-7)

    reversed = evaluate_state(T, center.P_Pa, reverse(x), reverse(m),
                              reverse(s), reverse(E), reverse(M), K, "vapor")
    @test isapprox(state.rho_mol_m3, reversed.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(state.lnphi, reverse(reversed.lnphi); rtol=1.0e-9)
end

@testset "Titan density branches and VLE" begin
    m, s, E, M = parameters((nitrogen, methane))
    K = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    liq = evaluate_state(90.0, 1.5e5, x, m, s, E, M, K, "liquid")
    vap = evaluate_state(90.0, 1.5e5, x, m, s, E, M, K, "vapor")
    stable = evaluate_state(90.0, 1.5e5, x, m, s, E, M, K, "stable")
    @test liq.rho_mol_m3 > vap.rho_mol_m3
    @test stable.Gres_J_mol <= min(liq.Gres_J_mol, vap.Gres_J_mol) + 1.0e-7

    for x1 in (0.0, 0.2, 0.5, 0.8, 1.0)
        xl = [x1, 1.0 - x1]
        bubble = bubble_point(110.0, xl, m, s, E, M, K)
        @test bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(110.0, bubble.P_Pa, xl, m, s, E, M, K, "liquid")
        v = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                           m, s, E, M, K, "vapor")
        @test isapprox(l.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1.0e-8)
        @test isapprox(v.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1.0e-8)
        @test isapprox(xl .* exp.(l.lnphi),
                       bubble.y_vapor .* exp.(v.lnphi);
                       rtol=1.0e-7, atol=1.0e-10)
    end
end

@testset "Validation and dilute limit" begin
    m, s, E, M = parameters((methane,))
    K = zeros(1, 1)
    dilute = evaluate_pressure(300.0, 1.0e-7, [1.0], m, s, E, K)
    @test abs(dilute.Z - 1.0) < 1.0e-9
    @test abs(dilute.Ares_J_mol) < 1.0e-6
    @test_throws ArgumentError evaluate_pressure(0.0, 2.0, [1.0], m, s, E, K)
    @test_throws ArgumentError evaluate_pressure(300.0, -2.0, [1.0], m, s, E, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 2.0, [0.9], m, s, E, K)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 2.0, [1.0], m, s, E, zeros(2, 2))
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, s, E, M, K, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m, s, E, M, K, "unknown")
    @test_throws ArgumentError bubble_point(110.0, [1.0], m, s, E, M, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 2.0, [0.5, 0.5],
        [1.0, 1.2], [3.4, 3.7], [120.0, 150.0], [0.0 0.01; 0.02 0.0])
end