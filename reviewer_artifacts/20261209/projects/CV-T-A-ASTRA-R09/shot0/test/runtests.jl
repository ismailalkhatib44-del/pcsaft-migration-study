using Test
using TitanPCSAFT

# Public values are validation data only; they are not used by the EOS.
const COMPONENTS = (
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770)
)

function parameters(ids, k=0.0)
    mw = [COMPONENTS[i][1] for i in ids]
    m = [COMPONENTS[i][2] for i in ids]
    s = [COMPONENTS[i][3] for i in ids]
    e = [COMPONENTS[i][4] for i in ids]
    K = zeros(length(ids), length(ids))
    if length(ids) == 2
        K[1, 2] = k
        K[2, 1] = k
    end
    return m, s, e, mw, K
end

const PUBLIC_STATES = [
    (1, 0, 298.15, 1.0e6, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1.0e7, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1.0e6, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1.0e7, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1.0e6, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1.0e7, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1.0e6, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1.0e7, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2.0e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8.0e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8.0e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8.0e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2.0e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8.0e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8.0e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8.0e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2.0e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8.0e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8.0e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8.0e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Twenty supplied homogeneous references" begin
    for row in PUBLIC_STATES
        i, j, T, P, x1, k, rho, Z, A, H, S = row
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1 - x1]
        m, s, e, mw, K = parameters(ids, k)
        q = evaluate_state(T, P, x, m, s, e, mw, K, "stable")
        @test q.converged
        @test isapprox(q.rho_mol_m3, rho; rtol=2.0e-4, atol=0.05)
        @test isapprox(q.Z, Z; atol=6.0e-5)
        @test isapprox(q.Ares_J_mol, A; rtol=4.0e-4, atol=0.04)
        @test isapprox(q.Hres_J_mol, H; rtol=4.0e-4, atol=0.10)
        @test isapprox(q.Sres_J_mol_K, S; rtol=5.0e-4, atol=0.0015)
        p = evaluate_pressure(T, q.rho_mol_m3, x, m, s, e, K)
        @test isapprox(p.P_Pa, P; rtol=3.0e-8, atol=1.0e-6)
        @test isapprox(sum(x .* q.lnphi), q.Gres_J_mol / (R * T);
                       atol=2.0e-11)
    end
end

const FUGACITY_REFERENCES = [
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803)
]

@testset "Supplied fugacity references" begin
    for (index, phi1, phi2) in FUGACITY_REFERENCES
        row = PUBLIC_STATES[index]
        i, j, T, P, x1, k = row[1:6]
        m, s, e, mw, K = parameters([i, j], k)
        q = evaluate_state(T, P, [x1, 1 - x1], m, s, e, mw, K, "stable")
        @test isapprox(exp(q.lnphi[1]), phi1; rtol=0.001, atol=1.0e-5)
        @test isapprox(exp(q.lnphi[2]), phi2; rtol=0.001, atol=1.0e-5)
    end
end

const BUBBLE_REFERENCES = [
    (1, 2, 110.0, 0.2, 0.03, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
    (1, 2, 110.0, 0.5, 0.03, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    (1, 2, 110.0, 0.8, 0.03, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    (2, 3, 230.0, 0.2, 0.00, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    (2, 3, 230.0, 0.5, 0.00, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    (2, 3, 230.0, 0.65, 0.00, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
    (3, 4, 320.0, 0.2, 0.00, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
    (3, 4, 320.0, 0.5, 0.00, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
    (3, 4, 320.0, 0.8, 0.00, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906)
]

@testset "Nine supplied bubble references" begin
    for (i, j, T, x1, k, P, y1, rhoL, rhoV) in BUBBLE_REFERENCES
        m, s, e, mw, K = parameters([i, j], k)
        x = [x1, 1 - x1]
        q = bubble_point(T, x, m, s, e, mw, K)
        @test q.converged
        if q.converged
            @test abs(q.P_Pa - P) <= 0.005 * P + 1000
            @test abs(q.y_vapor[1] - y1) <= 0.001
            @test isapprox(sum(q.y_vapor), 1.0; atol=2.0e-15)
            @test abs(q.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
            @test abs(q.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
            @test q.rho_liquid_mol_m3 > q.rho_vapor_mol_m3 > 0
            @test maximum(abs.(q.log_fugacity_residual)) < 5.0e-8
        end
    end
end

@testset "Thermodynamic identities and parameter symmetry" begin
    m, s, e, mw, K = parameters([1, 2], 0.03)
    x = [0.3, 0.7]
    T = 298.15
    P = 8.0e6
    q = evaluate_state(T, P, x, m, s, e, mw, K, "stable")
    rev = [2, 1]
    qr = evaluate_state(T, P, x[rev], m[rev], s[rev], e[rev],
                        mw[rev], K[rev, rev], "stable")
    @test isapprox(q.rho_mol_m3, qr.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(q.lnphi[rev], qr.lnphi; atol=1.0e-10)
    dt = T * 1.0e-4
    ap = evaluate_pressure(T + dt, q.rho_mol_m3, x, m, s, e, K).Ares_J_mol
    am = evaluate_pressure(T - dt, q.rho_mol_m3, x, m, s, e, K).Ares_J_mol
    @test isapprox(q.Sres_J_mol_K, -(ap - am) / (2 * dt);
                   rtol=2.0e-6, atol=1.0e-7)
    @test isapprox(q.Hres_J_mol,
                   q.Ares_J_mol + T * q.Sres_J_mol_K + R * T * (q.Z - 1);
                   atol=1.0e-9)
    @test isapprox(q.Hres_J_mol - T * q.Sres_PT_J_mol_K,
                   q.Gres_J_mol; atol=1.0e-9)

    ideal = evaluate_pressure(300.0, 0.0, x, m, s, e, K)
    @test ideal.P_Pa == 0
    @test ideal.Z == 1
    @test ideal.Ares_J_mol == 0
    dilute = evaluate_state(300.0, 0.01, x, m, s, e, mw, K, "vapor")
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
    @test maximum(abs.(dilute.lnphi)) < 1.0e-8

    @test_throws ArgumentError evaluate_state(0.0, P, x, m, s, e, mw, K, "stable")
    @test_throws ArgumentError evaluate_state(T, -P, x, m, s, e, mw, K, "stable")
    @test_throws ArgumentError evaluate_state(T, P, [0.2, 0.2], m, s, e, mw, K, "stable")
    @test_throws ArgumentError evaluate_state(T, P, [-0.1, 1.1], m, s, e, mw, K, "stable")
    @test_throws ArgumentError evaluate_state(T, P, x, m, s, e, mw, K, "unknown")
    @test_throws ArgumentError evaluate_pressure(T, 100.0, x, m, s, e, zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(T, 100.0, x, m, s, e, [0.0 0.02; 0.03 0.0])
end