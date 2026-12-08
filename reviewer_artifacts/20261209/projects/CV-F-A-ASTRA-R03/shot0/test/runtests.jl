using Test
using PCSAFT

const M = [
    (m = 1.2414, s = 3.2992, e = 89.223, mw = 28.0134),
    (m = 1.0000, s = 3.7039, e = 150.030, mw = 16.0425),
    (m = 2.0020, s = 3.6184, e = 208.110, mw = 44.0956),
    (m = 3.0576, s = 3.7983, e = 236.770, mw = 86.1754)
]

function inputs(ids, k = 0.0)
    a = M[ids]
    n = length(ids)
    kk = zeros(n, n)
    if n == 2
        kk[1, 2] = kk[2, 1] = k
    end
    return ([v.m for v in a], [v.s for v in a], [v.e for v in a],
            [v.mw for v in a], kk)
end

# Public rows are validation data only; production code contains no fluid IDs.
const PUBLIC = [
    (298.15, 1e6,  [1],   1.00, 0.00, 404.64,  0.9969, -7.9182,    -68.22,    -0.1768),
    (298.15, 1e7,  [1],   1.00, 0.00, 4062.73, 0.9929, -50.5755,   -608.18,   -1.8113),
    (298.15, 1e6,  [2],   1.00, 0.00, 411.07,  0.9813, -46.8815,   -163.74,   -0.2367),
    (298.15, 1e7,  [2],   1.00, 0.00, 4815.90, 0.8376, -478.8895,  -1693.05,  -2.7223),
    (423.15, 1e6,  [3],   1.00, 0.00, 301.06,  0.9441, -199.8159,  -615.21,   -0.5170),
    (423.15, 1e7,  [3],   1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56,  -9.5284),
    (548.15, 1e6,  [4],   1.00, 0.00, 243.31,  0.9018, -462.6493,  -1444.48,  -0.9745),
    (548.15, 1e7,  [4],   1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6,  [1,2], 0.50, 0.03, 822.09,  0.9814, -47.8709,   -216.35,   -0.4103),
    (298.15, 8e6,  [1,2], 0.25, 0.03, 3561.67, 0.9061, -269.2326,  -1067.81,  -1.8976),
    (298.15, 8e6,  [1,2], 0.50, 0.03, 3431.49, 0.9405, -177.2957,  -837.18,   -1.7182),
    (298.15, 8e6,  [1,2], 0.75, 0.03, 3333.73, 0.9680, -103.8937,  -651.16,   -1.5698),
    (423.15, 2e6,  [2,3], 0.50, 0.00, 596.37,  0.9532, -169.1060,  -580.44,   -0.5830),
    (423.15, 8e6,  [2,3], 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81,  -4.1349),
    (423.15, 8e6,  [2,3], 0.50, 0.00, 2751.76, 0.8263, -706.2933,  -2441.60,  -2.6569),
    (423.15, 8e6,  [2,3], 0.75, 0.00, 2483.84, 0.9155, -339.8320,  -1374.14,  -1.7414),
    (548.15, 2e6,  [3,4], 0.50, 0.00, 491.64,  0.8926, -512.7661,  -1676.75,  -1.2304),
    (548.15, 8e6,  [3,4], 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6,  [3,4], 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79,  -6.7525),
    (548.15, 8e6,  [3,4], 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77,  -4.4211)
]

@testset "Public homogeneous states" begin
    for row in PUBLIC
        T, P, ids, x1, k, rho, Z, A, H, S = row
        m, s, e, mw, kk = inputs(ids, k)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        v = evaluate_state(T, P, x, m, s, e, mw, kk, "stable")
        @test v.converged
        @test isapprox(v.rho_mol_m3, rho; rtol = 3e-4, atol = 0.02)
        @test isapprox(v.Z, Z; atol = 8e-5)
        @test isapprox(v.Ares_J_mol, A; rtol = 6e-4, atol = 0.03)
        @test isapprox(v.Hres_J_mol, H; rtol = 8e-4, atol = 0.08)
        @test isapprox(v.Sres_J_mol_K, S; rtol = 1e-3, atol = 0.003)
        w = evaluate_pressure(T, v.rho_mol_m3, x, m, s, e, kk)
        @test isapprox(w.P_Pa, P; rtol = 1e-8, atol = 1e-3)
        @test isapprox(v.Hres_J_mol - T * v.Sres_J_mol_K,
                       v.Ares_J_mol + R * T * (v.Z - 1.0); atol = 1e-8)
        @test isapprox(v.Gres_J_mol / (R * T), sum(x .* v.lnphi); atol = 2e-10)
    end
end

@testset "Public fugacities" begin
    refs = [
        (9,  0.99638409300051378, 0.96594491322778897),
        (10, 1.0085434844332986,  0.86816902826881492),
        (11, 0.99261692620723663, 0.87639600879985691),
        (12, 0.98428009751892209, 0.8886797414182882),
        (13, 1.0040696264200901,  0.90671171562744468),
        (14, 1.137034581456116,   0.63532219578890803)
    ]
    for (i, f1, f2) in refs
        T, P, ids, x1, k = PUBLIC[i][1:5]
        m, s, e, mw, kk = inputs(ids, k)
        v = evaluate_state(T, P, [x1, 1 - x1], m, s, e, mw, kk, "stable")
        @test isapprox(v.phi[1], f1; rtol = 1e-3, atol = 1e-5)
        @test isapprox(v.phi[2], f2; rtol = 1e-3, atol = 1e-5)
    end
end

@testset "Independent differential and symmetry checks" begin
    m, s, e, mw, kk = inputs([2, 3])
    T, rho, x = 325.0, 2100.0, [0.35, 0.65]
    v = evaluate_pressure(T, rho, x, m, s, e, kk)
    h = rho * 1e-4
    am2 = evaluate_pressure(T, rho - 2h, x, m, s, e, kk).Ares_J_mol
    am1 = evaluate_pressure(T, rho - h, x, m, s, e, kk).Ares_J_mol
    ap1 = evaluate_pressure(T, rho + h, x, m, s, e, kk).Ares_J_mol
    ap2 = evaluate_pressure(T, rho + 2h, x, m, s, e, kk).Ares_J_mol
    da = (am2 - 8am1 + 8ap1 - ap2) / (12h)
    @test isapprox(v.Z, 1 + rho * da / (R * T); rtol = 2e-8, atol = 2e-8)
    p = evaluate_state(423.15, 8e6, x, m, s, e, mw, kk, "stable")
    q = evaluate_state(423.15, 8e6, reverse(x), reverse(m), reverse(s),
                       reverse(e), reverse(mw), kk[end:-1:1, end:-1:1], "stable")
    @test isapprox(p.rho_mol_m3, q.rho_mol_m3; rtol = 1e-10)
    @test all(isapprox.(p.lnphi, reverse(q.lnphi); atol = 1e-10))
    zero_state = evaluate_pressure(T, 0.0, x, m, s, e, kk)
    @test zero_state.Z == 1.0
    @test zero_state.P_Pa == 0.0
    @test zero_state.Ares_J_mol == 0.0
    @test_throws ArgumentError evaluate_pressure(-1.0, rho, x, m, s, e, kk)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.7, 0.7], m, s, e, kk)
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, s, e, mw, kk, "stable")
    @test_throws DimensionMismatch evaluate_pressure(T, rho, [1.0], m, s, e, kk)
end

@testset "Public binary bubble points" begin
    refs = [
        (110.0, [1,2], 0.03, 0.20, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
        (110.0, [1,2], 0.03, 0.50, 852398.2826599112,  0.9179732310657825, 25429.619792173275, 1104.2535359385286),
        (110.0, [1,2], 0.03, 0.80, 1181814.649573612,  0.9631577839247548, 23920.71290166181,  1657.1571345689167),
        (230.0, [2,3], 0.00, 0.20, 1896717.7223157017, 0.9344545956945454, 14056.40663214564,  1111.4098042329963),
        (230.0, [2,3], 0.00, 0.50, 4772200.340716228,  0.9575369907804114, 15309.891320543467, 3442.9827935899625),
        (230.0, [2,3], 0.00, 0.65, 6287002.442730186,  0.9527438055981285, 15545.320036513773, 5413.734386659328),
        (320.0, [3,4], 0.00, 0.20, 303604.0263022044,  0.8587860522549415, 7852.118129114919,  120.03412025846812),
        (320.0, [3,4], 0.00, 0.50, 730617.8159013254,  0.956006051786532,  8788.39269658902,   307.0783460380258),
        (320.0, [3,4], 0.00, 0.80, 1219911.885996888,  0.9865035641696666, 9816.185787641556,  557.6382807353906)
    ]
    for (T, ids, k, x1, P, y1, rl, rv) in refs
        m, s, e, mw, kk = inputs(ids, k)
        x = [x1, 1 - x1]
        b = bubble_point(T, x, m, s, e, mw, kk)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test abs(b.rho_liquid_mol_m3 - rl) <= 0.005 * rl + 0.1
            @test abs(b.rho_vapor_mol_m3 - rv) <= 0.005 * rv + 0.1
            @test isapprox(sum(b.y_vapor), 1.0; atol = 1e-14)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
            L = evaluate_state(T, b.P_Pa, x, m, s, e, mw, kk, "liquid")
            V = evaluate_state(T, b.P_Pa, b.y_vapor, m, s, e, mw, kk, "vapor")
            fug = log.(x) .+ L.lnphi .- log.(b.y_vapor) .- V.lnphi
            @test maximum(abs.(fug)) < 1e-7
        end
    end
end