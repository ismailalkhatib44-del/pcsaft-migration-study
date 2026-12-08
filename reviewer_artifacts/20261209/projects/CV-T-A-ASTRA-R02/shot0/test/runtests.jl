using Test
using TitanPCSAFT

const MM = [1.2414, 1.0, 2.0020, 3.0576]
const SS = [3.2992, 3.7039, 3.6184, 3.7983]
const EE = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

function inputs(ids, x, k)
    n = length(ids)
    K = zeros(n, n)
    if n == 2
        K[1, 2] = K[2, 1] = k
    end
    return x, MM[ids], SS[ids], EE[ids], MW[ids], K
end

@testset "Public homogeneous states" begin
    # id, T[K], P[Pa], component indices, x1, kij,
    # density, Z, Ares, Hres, fixed-volume Sres
    rows = [
        (1, 298.15, 1e6, [1], 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
        (2, 298.15, 1e7, [1], 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
        (3, 298.15, 1e6, [2], 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
        (4, 298.15, 1e7, [2], 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
        (5, 423.15, 1e6, [3], 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
        (6, 423.15, 1e7, [3], 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
        (7, 548.15, 1e6, [4], 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
        (8, 548.15, 1e7, [4], 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
        (9, 298.15, 2e6, [1, 2], 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
        (10, 298.15, 8e6, [1, 2], 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
        (11, 298.15, 8e6, [1, 2], 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
        (12, 298.15, 8e6, [1, 2], 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
        (13, 423.15, 2e6, [2, 3], 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
        (14, 423.15, 8e6, [2, 3], 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
        (15, 423.15, 8e6, [2, 3], 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
        (16, 423.15, 8e6, [2, 3], 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
        (17, 548.15, 2e6, [3, 4], 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
        (18, 548.15, 8e6, [3, 4], 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
        (19, 548.15, 8e6, [3, 4], 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
        (20, 548.15, 8e6, [3, 4], 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
    ]

    for row in rows
        id, T, P, ids, x1, k, rho, Z, A, H, S = row
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        x, m, sigma, energy, mass, K = inputs(ids, x, k)
        s = evaluate_state(T, P, x, m, sigma, energy, mass, K, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol = 2e-4, atol = 0.02)
        @test isapprox(s.Z, Z; rtol = 2e-4, atol = 6e-5)
        @test isapprox(s.Ares_J_mol, A; rtol = 5e-4, atol = 0.05)
        @test isapprox(s.Hres_J_mol, H; rtol = 5e-4, atol = 0.1)
        @test isapprox(s.Sres_J_mol_K, S; rtol = 5e-4, atol = 0.005)
        q = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, energy, K)
        @test q.converged
        @test isapprox(q.P_Pa, P; rtol = 1e-7, atol = 1e-4)
    end
end

@testset "Public fugacities" begin
    rows = [
        (298.15, 2e6, [1, 2], 0.5, 0.03, 0.99638409300051378, 0.96594491322778897),
        (298.15, 8e6, [1, 2], 0.25, 0.03, 1.0085434844332986, 0.86816902826881492),
        (298.15, 8e6, [1, 2], 0.5, 0.03, 0.99261692620723663, 0.87639600879985691),
        (298.15, 8e6, [1, 2], 0.75, 0.03, 0.98428009751892209, 0.8886797414182882),
        (423.15, 2e6, [2, 3], 0.5, 0.0, 1.0040696264200901, 0.90671171562744468),
        (423.15, 8e6, [2, 3], 0.25, 0.0, 1.137034581456116, 0.63532219578890803),
    ]
    for (T, P, ids, x1, k, phi1, phi2) in rows
        x, m, sigma, energy, mass, K = inputs(ids, [x1, 1.0 - x1], k)
        s = evaluate_state(T, P, x, m, sigma, energy, mass, K, "stable")
        @test s.converged
        @test isapprox(exp(s.lnphi[1]), phi1; rtol = 1e-3, atol = 1e-5)
        @test isapprox(exp(s.lnphi[2]), phi2; rtol = 1e-3, atol = 1e-5)
        @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T); atol = 2e-11)
    end
end

@testset "Public bubble points" begin
    rows = [
        (110.0, [1, 2], 0.2, 0.03, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
        (110.0, [1, 2], 0.5, 0.03, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
        (110.0, [1, 2], 0.8, 0.03, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
        (230.0, [2, 3], 0.2, 0.0, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
        (230.0, [2, 3], 0.5, 0.0, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
        (230.0, [2, 3], 0.65, 0.0, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
        (320.0, [3, 4], 0.2, 0.0, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
        (320.0, [3, 4], 0.5, 0.0, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
        (320.0, [3, 4], 0.8, 0.0, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906),
    ]
    for (T, ids, x1, k, P, y1, rhoL, rhoV) in rows
        x, m, sigma, energy, mass, K = inputs(ids, [x1, 1.0 - x1], k)
        b = bubble_point(T, x, m, sigma, energy, mass, K)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test isapprox(sum(b.y_vapor), 1.0; atol = 2e-15)
            @test all(v -> v >= 0.0, b.y_vapor)
            @test abs(b.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
            @test abs(b.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
            liquid = evaluate_state(T, b.P_Pa, x, m, sigma, energy, mass, K, "liquid")
            vapor = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, energy, mass, K, "vapor")
            @test maximum(abs.(log.(x) .+ liquid.lnphi .-
                               log.(b.y_vapor) .- vapor.lnphi)) < 1e-7
        end
    end
end

@testset "Thermodynamic identities and input behavior" begin
    x, m, sigma, energy, mass, K = inputs([1, 2], [0.2, 0.8], 0.03)
    T = 298.15
    rho = 2400.0
    h = rho * 1e-5
    q = evaluate_pressure(T, rho, x, m, sigma, energy, K)
    qp = evaluate_pressure(T, rho + h, x, m, sigma, energy, K)
    qm = evaluate_pressure(T, rho - h, x, m, sigma, energy, K)
    dA = (qp.Ares_J_mol - qm.Ares_J_mol) / (2h)
    @test isapprox(q.Z, 1.0 + rho * dA / (R * T); rtol = 2e-7)
    @test isapprox(q.dP_drho_T, (qp.P_Pa - qm.P_Pa) / (2h); rtol = 2e-7)

    s = evaluate_state(T, 8e6, x, m, sigma, energy, mass, K, "stable")
    @test isapprox(s.Hres_J_mol,
                   s.Ares_J_mol + T * s.Sres_J_mol_K + R * T * (s.Z - 1.0);
                   atol = 2e-9)
    @test isapprox(s.Gres_J_mol, s.Hres_J_mol - T * s.Sres_PT_J_mol_K; atol = 2e-9)

    reversed = evaluate_state(T, 8e6, reverse(x), reverse(m), reverse(sigma),
                              reverse(energy), reverse(mass), K[2:-1:1, 2:-1:1], "stable")
    @test isapprox(reversed.rho_mol_m3, s.rho_mol_m3; rtol = 2e-12)
    @test isapprox(reverse(reversed.lnphi), s.lnphi; atol = 2e-11)

    vacuum = evaluate_pressure(T, 0.0, x, m, sigma, energy, K)
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0

    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, energy, mass, K, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, energy, mass, K, "vapor")
    @test liquid.converged && vapor.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3

    @test_throws ArgumentError evaluate_pressure(0.0, rho, x, m, sigma, energy, K)
    @test_throws ArgumentError evaluate_pressure(T, -rho, x, m, sigma, energy, K)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.2, 0.7], m, sigma, energy, K)
    @test_throws ArgumentError evaluate_pressure(T, rho, [-0.2, 1.2], m, sigma, energy, K)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, sigma, energy, [0.0 0.03; 0.02 0.0])
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, sigma, energy, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(T, 1e5, x, m, sigma, energy, mass, K, "unknown")
end