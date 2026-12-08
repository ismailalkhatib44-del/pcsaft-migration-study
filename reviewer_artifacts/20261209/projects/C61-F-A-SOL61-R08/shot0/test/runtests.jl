using Test
using PCSAFT

const M = [1.2414, 1.0, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const EPS = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

# Public rows are used exclusively as test expectations.
const PUBLIC = [
    (298.15, 1e6, [1], [1.0], 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, [1], [1.0], 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, [2], [1.0], 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, [2], [1.0], 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, [3], [1.0], 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, [3], [1.0], 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, [4], [1.0], 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, [4], [1.0], 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, [1,2], [0.5,0.5], 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, [1,2], [0.25,0.75], 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, [1,2], [0.5,0.5], 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, [1,2], [0.75,0.25], 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, [2,3], [0.5,0.5], 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, [2,3], [0.25,0.75], 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, [2,3], [0.5,0.5], 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, [2,3], [0.75,0.25], 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, [3,4], [0.5,0.5], 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, [3,4], [0.25,0.75], 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, [3,4], [0.5,0.5], 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, [3,4], [0.75,0.25], 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

function interaction(n, k)
    return n == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
end

@testset "Public homogeneous states" begin
    for row in PUBLIC
        T, P, ids, x, k, rho, Z, A, H, S = row
        kij = interaction(length(ids), k)
        s = evaluate_state(T, P, x, M[ids], SIGMA[ids], EPS[ids],
                           MW[ids], kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=0.002, atol=0.03)
        @test isapprox(s.Z, Z; rtol=0.002, atol=1e-4)
        @test isapprox(s.Ares_J_mol, A; rtol=0.002, atol=0.1)
        @test isapprox(s.Hres_J_mol, H; rtol=0.002, atol=0.2)
        @test isapprox(s.Sres_J_mol_K, S; rtol=0.002, atol=0.002)
        p = evaluate_pressure(T, s.rho_mol_m3, x, M[ids], SIGMA[ids],
                              EPS[ids], kij)
        @test p.converged
        @test isapprox(p.P_Pa, P; rtol=1e-6, atol=1e-4)
    end
end

@testset "Public fugacity" begin
    refs = [
        (9, [0.99638409300051378, 0.96594491322778897]),
        (10, [1.0085434844332986, 0.86816902826881492]),
        (11, [0.99261692620723663, 0.87639600879985691]),
        (12, [0.98428009751892209, 0.8886797414182882]),
        (13, [1.0040696264200901, 0.90671171562744468]),
        (14, [1.137034581456116, 0.63532219578890803])
    ]
    for (index, expected) in refs
        T, P, ids, x, k = PUBLIC[index][1:5]
        s = evaluate_state(T, P, x, M[ids], SIGMA[ids], EPS[ids], MW[ids],
                           interaction(2, k), "stable")
        @test s.converged
        for i in 1:2
            @test isapprox(s.phi[i], expected[i]; rtol=0.001, atol=1e-5)
        end
    end
end

@testset "Thermodynamic identities and input checks" begin
    ids = [1, 2]
    x = [0.37, 0.63]
    k = interaction(2, 0.03)
    T = 298.15
    rho = 2500.0
    dr = 0.02
    dt = 0.002

    p = evaluate_pressure(T, rho, x, M[ids], SIGMA[ids], EPS[ids], k)
    ap = evaluate_pressure(T, rho + dr, x, M[ids], SIGMA[ids], EPS[ids], k)
    am = evaluate_pressure(T, rho - dr, x, M[ids], SIGMA[ids], EPS[ids], k)
    derivative = (ap.Ares_J_mol - am.Ares_J_mol) / (2dr * R * T)
    @test isapprox(p.Z, 1.0 + rho * derivative; rtol=2e-7)

    s = evaluate_state(T, p.P_Pa, x, M[ids], SIGMA[ids], EPS[ids], MW[ids], k)
    atp = evaluate_pressure(T + dt, rho, x, M[ids], SIGMA[ids], EPS[ids], k)
    atm = evaluate_pressure(T - dt, rho, x, M[ids], SIGMA[ids], EPS[ids], k)
    aT = (atp.Ares_J_mol / (R * (T + dt)) -
          atm.Ares_J_mol / (R * (T - dt))) / (2dt)
    @test isapprox(s.Hres_J_mol, R*T*(-T*aT + s.Z - 1); rtol=2e-7)
    @test isapprox(s.Sres_TP_J_mol_K,
                   s.Sres_J_mol_K + R*log(s.Z); atol=1e-12)
    @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R*T); atol=1e-11)

    swapped = evaluate_state(T, p.P_Pa, reverse(x), reverse(M[ids]),
                             reverse(SIGMA[ids]), reverse(EPS[ids]),
                             reverse(MW[ids]), k)
    @test isapprox(swapped.rho_mol_m3, s.rho_mol_m3; rtol=1e-10)
    @test all(isapprox.(reverse(swapped.phi), s.phi; rtol=1e-10))

    vacuum = evaluate_pressure(T, 0.0, x, M[ids], SIGMA[ids], EPS[ids], k)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0

    @test_throws ArgumentError evaluate_pressure(-1.0, rho, x, M[ids],
                                                 SIGMA[ids], EPS[ids], k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.2, 0.3], M[ids],
                                                 SIGMA[ids], EPS[ids], k)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, [1.0],
                                                 SIGMA[ids], EPS[ids], k)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, M[ids],
                                                 SIGMA[ids], EPS[ids],
                                                 [0.0 0.02; 0.03 0.0])
end

@testset "Public binary bubble points" begin
    refs = [
        (110.0, [1,2], 0.2, 0.03, 472579.46698263625,
         0.8243041722003566, 26193.127074656597, 566.9511016425299),
        (110.0, [1,2], 0.5, 0.03, 852398.2826599112,
         0.9179732310657825, 25429.619792173275, 1104.2535359385286),
        (110.0, [1,2], 0.8, 0.03, 1181814.649573612,
         0.9631577839247548, 23920.71290166181, 1657.1571345689167),
        (230.0, [2,3], 0.2, 0.0, 1896717.7223157017,
         0.9344545956945454, 14056.40663214564, 1111.4098042329963),
        (230.0, [2,3], 0.5, 0.0, 4772200.340716228,
         0.9575369907804114, 15309.891320543467, 3442.9827935899625),
        (230.0, [2,3], 0.65, 0.0, 6287002.442730186,
         0.9527438055981285, 15545.320036513773, 5413.734386659328),
        (320.0, [3,4], 0.2, 0.0, 303604.0263022044,
         0.8587860522549415, 7852.118129114919, 120.03412025846812),
        (320.0, [3,4], 0.5, 0.0, 730617.8159013254,
         0.956006051786532, 8788.39269658902, 307.0783460380258),
        (320.0, [3,4], 0.8, 0.0, 1219911.885996888,
         0.9865035641696666, 9816.185787641556, 557.6382807353906)
    ]

    for (T, ids, x1, ki, P, y1, rl, rv) in refs
        x = [x1, 1.0 - x1]
        k = interaction(2, ki)
        b = bubble_point(T, x, M[ids], SIGMA[ids], EPS[ids], MW[ids], k)
        @test b.converged
        @test isapprox(b.P_Pa, P; rtol=0.005, atol=1000.0)
        @test abs(b.y_vapor[1] - y1) <= 0.001
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test all(>(0.0), b.y_vapor)
        @test isapprox(b.rho_liquid_mol_m3, rl; rtol=0.005, atol=0.1)
        @test isapprox(b.rho_vapor_mol_m3, rv; rtol=0.005, atol=0.1)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
        @test maximum(abs.(b.fugacity_residual)) < 2e-8
        @test abs(b.pressure_residual_liquid) < 1e-6
        @test abs(b.pressure_residual_vapor) < 1e-6
    end
end