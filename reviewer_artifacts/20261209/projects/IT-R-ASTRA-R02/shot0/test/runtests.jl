using Test
using TitanPCSAFT

const MSEG = [1.2414, 1.0, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSILON = [89.223, 150.030, 208.110, 236.770]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

# Supplied EgiChem reference rows, rounded as in the frozen packet:
# components, T/K, P/Pa, x1, kij, rho/mol m^-3, Z, A/J mol^-1,
# H/J mol^-1, S/J mol^-1 K^-1.
const PUBLIC_ROWS = [
    ([1], 298.15, 1e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ([1], 298.15, 1e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ([2], 298.15, 1e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ([3], 423.15, 1e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ([4], 548.15, 1e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ([1,2], 298.15, 2e6, 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ([1,2], 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ([1,2], 298.15, 8e6, 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ([1,2], 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ([2,3], 423.15, 2e6, 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ([2,3], 423.15, 8e6, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ([2,3], 423.15, 8e6, 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ([2,3], 423.15, 8e6, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ([3,4], 548.15, 2e6, 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ([3,4], 548.15, 8e6, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ([3,4], 548.15, 8e6, 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ([3,4], 548.15, 8e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
]

@testset "Twenty public reference states" begin
    for (ids, T, P, x1, k, rho, Z, A, H, S) in PUBLIC_ROWS
        n = length(ids)
        x = n == 1 ? [1.0] : [x1, 1 - x1]
        K = n == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
        s = evaluate_state(T, P, x, MSEG[ids], SIGMA[ids], EPSILON[ids],
                           MASS[ids], K, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=5e-4, atol=0.02)
        @test isapprox(s.Z, Z; rtol=5e-4, atol=6e-5)
        @test isapprox(s.Ares_J_mol, A; rtol=1e-3, atol=0.05)
        @test isapprox(s.Hres_J_mol, H; rtol=2e-3, atol=0.2)
        @test isapprox(s.Sres_J_mol_K, S; rtol=3e-3, atol=0.01)
        p = evaluate_pressure(T, s.rho_mol_m3, x,
                              MSEG[ids], SIGMA[ids], EPSILON[ids], K)
        @test isapprox(p.P_Pa, P; rtol=3e-9, atol=3e-5)
        @test isapprox(s.Hres_J_mol,
                       s.Ares_J_mol + T * s.Sres_J_mol_K + R * T * (s.Z - 1);
                       rtol=1e-12, atol=1e-9)
        @test isapprox(sum(x .* s.lnphi),
                       s.Ares_J_mol / (R * T) + s.Z - 1 - log(s.Z);
                       rtol=1e-11, atol=1e-11)
    end
end

@testset "Differential and limiting identities" begin
    m, sig, epsk = MSEG[1:2], SIGMA[1:2], EPSILON[1:2]
    K = [0.0 0.03; 0.03 0.0]
    x = [0.3, 0.7]
    T, rho = 240.0, 1500.0
    base = evaluate_pressure(T, rho, x, m, sig, epsk, K)
    h = rho * 1e-4
    ap = evaluate_pressure(T, rho + h, x, m, sig, epsk, K).Ares_J_mol / (R * T)
    am = evaluate_pressure(T, rho - h, x, m, sig, epsk, K).Ares_J_mol / (R * T)
    @test isapprox(base.Z - 1, rho * (ap - am) / (2 * h);
                   rtol=2e-6, atol=1e-9)

    vacuum = evaluate_pressure(T, 0.0, x, m, sig, epsk, K)
    @test vacuum.P_Pa == 0.0
    @test vacuum.Ares_J_mol == 0.0
    @test vacuum.Z == 1.0

    dilute = evaluate_state(T, 0.01, x, m, sig, epsk, MASS[1:2], K, "vapor")
    @test isapprox(dilute.Z, 1.0; atol=1e-7)
    @test maximum(abs, dilute.lnphi) < 1e-7

    # An absent component must not change the pure-fluid pressure.
    pure = evaluate_pressure(T, rho, [1.0], [m[1]], [sig[1]], [epsk[1]], zeros(1,1))
    endpoint = evaluate_pressure(T, rho, [1.0, 0.0], m, sig, epsk, K)
    @test isapprox(pure.P_Pa, endpoint.P_Pa; rtol=1e-13)
    @test isapprox(pure.Ares_J_mol, endpoint.Ares_J_mol; rtol=1e-13)

    # Component order is immaterial when every input is permuted together.
    reverse_order = evaluate_state(T, 2e6, reverse(x), reverse(m), reverse(sig),
                                   reverse(epsk), reverse(MASS[1:2]), K, "stable")
    original = evaluate_state(T, 2e6, x, m, sig, epsk, MASS[1:2], K, "stable")
    @test isapprox(original.rho_mol_m3, reverse_order.rho_mol_m3; rtol=1e-10)
    @test isapprox(original.lnphi, reverse(reverse_order.lnphi); rtol=1e-9, atol=1e-10)
end

@testset "Binary coexistence and pure endpoint" begin
    m, sig, epsk, mass = MSEG[1:2], SIGMA[1:2], EPSILON[1:2], MASS[1:2]
    K = [0.0 0.03; 0.03 0.0]
    T, x = 110.0, [0.2, 0.8]
    b = bubble_point(T, x, m, sig, epsk, mass, K)
    @test b.converged
    @test b.P_Pa > 0
    @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
    @test all(t -> 0 < t < 1, b.y_vapor)
    @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3

    pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x, m, sig, epsk, K)
    pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor, m, sig, epsk, K)
    @test isapprox(pl.P_Pa, b.P_Pa; rtol=2e-8, atol=1e-5)
    @test isapprox(pv.P_Pa, b.P_Pa; rtol=2e-8, atol=1e-5)

    l = evaluate_state(T, b.P_Pa, x, m, sig, epsk, mass, K, "liquid")
    v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sig, epsk, mass, K, "vapor")
    @test maximum(abs, log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi) < 2e-6

    endpoint = bubble_point(T, [0.0, 1.0], m, sig, epsk, mass, K)
    @test endpoint.converged
    @test endpoint.y_vapor == [0.0, 1.0]
    @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    lp = evaluate_state(T, endpoint.P_Pa, [1.0], [m[2]], [sig[2]], [epsk[2]],
                        [mass[2]], zeros(1,1), "liquid")
    vp = evaluate_state(T, endpoint.P_Pa, [1.0], [m[2]], [sig[2]], [epsk[2]],
                        [mass[2]], zeros(1,1), "vapor")
    @test abs(lp.lnphi[1] - vp.lnphi[1]) < 2e-6
end

@testset "Clear input rejection" begin
    m, sig, epsk = [1.0], [3.7039], [150.03]
    K = zeros(1, 1)
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, sig, epsk, K)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sig, epsk, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5], m, sig, epsk, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-1.0], m, sig, epsk, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], m, [0.0], epsk, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], m, sig, epsk, zeros(2,2))
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, sig, epsk,
                                             [16.0425], K, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, sig, epsk,
                                             [16.0425], K, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5,0.5],
        [1.0,1.0], [3.7,3.8], [150.0,160.0], [0.0 0.1; 0.2 0.0])
end