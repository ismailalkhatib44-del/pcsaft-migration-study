using Test
using PCSAFT

const PARAMS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, Mw=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, Mw=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, Mw=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, Mw=86.1754),
]

function inputs(ids, x1, interaction)
    n = length(ids)
    x = n == 1 ? [1.0] : [x1, 1.0 - x1]
    m = [PARAMS[i].m for i in ids]
    sigma = [PARAMS[i].sigma for i in ids]
    epsilon = [PARAMS[i].epsilon for i in ids]
    Mw = [PARAMS[i].Mw for i in ids]
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = interaction
        kij[2, 1] = interaction
    end
    x, m, sigma, epsilon, Mw, kij
end

# Each row contains T, P, component indices, x1, kij,
# density, Z, Ares, Hres, and the public fixed-density residual entropy.
const STATES = [
    (298.15, 1e6, [1], 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, [1], 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, [2], 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, [2], 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, [3], 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, [3], 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, [4], 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, [4], 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, [1,2], 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, [1,2], 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, [1,2], 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, [1,2], 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, [2,3], 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, [2,3], 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, [2,3], 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, [2,3], 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, [3,4], 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, [3,4], 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, [3,4], 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, [3,4], 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
]

@testset "Public homogeneous states" begin
    for row in STATES
        T, P, ids, x1, k, rho, Z, A, H, S = row
        x, m, sigma, epsilon, Mw, kij = inputs(ids, x1, k)
        s = evaluate_state(T, P, x, m, sigma, epsilon, Mw, kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=0.001, atol=0.1)
        @test isapprox(s.Z, Z; rtol=0.0002, atol=0.0001)
        @test isapprox(s.Ares_J_mol, A; rtol=0.002, atol=0.02)
        @test isapprox(s.Hres_J_mol, H; rtol=0.002, atol=0.1)
        @test isapprox(s.Sres_J_mol_K, S; rtol=0.003, atol=0.002)
        p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test p.converged
        @test isapprox(p.P_Pa, P; rtol=1e-8)
        @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol=1e-10, atol=1e-9)
        @test isapprox(s.Sres_J_mol_K,
                       (s.Ures_J_mol - s.Ares_J_mol) / T; atol=1e-10)
        @test isapprox(s.Sres_TP_J_mol_K,
                       s.Sres_J_mol_K + R * log(s.Z); atol=1e-10)
    end
end

const PHI_REFERENCE = [
    (9,  0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803),
]

@testset "Public fugacity coefficients" begin
    for (index, phi1, phi2) in PHI_REFERENCE
        T, P, ids, x1, k = STATES[index][1:5]
        x, m, sigma, epsilon, Mw, kij = inputs(ids, x1, k)
        s = evaluate_state(T, P, x, m, sigma, epsilon, Mw, kij, "stable")
        @test s.converged
        @test abs(s.phi[1] - phi1) <= 0.001 * phi1 + 1e-5
        @test abs(s.phi[2] - phi2) <= 0.001 * phi2 + 1e-5
    end
end

const BUBBLES = [
    (110.0, [1,2], 0.20, 0.03, 472579.46698263625,
     0.8243041722003566, 26193.127074656597, 566.9511016425299),
    (110.0, [1,2], 0.50, 0.03, 852398.2826599112,
     0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    (110.0, [1,2], 0.80, 0.03, 1181814.649573612,
     0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    (230.0, [2,3], 0.20, 0.0, 1896717.7223157017,
     0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    (230.0, [2,3], 0.50, 0.0, 4772200.340716228,
     0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    (230.0, [2,3], 0.65, 0.0, 6287002.442730186,
     0.9527438055981285, 15545.320036513773, 5413.734386659328),
    (320.0, [3,4], 0.20, 0.0, 303604.0263022044,
     0.8587860522549415, 7852.118129114919, 120.03412025846812),
    (320.0, [3,4], 0.50, 0.0, 730617.8159013254,
     0.956006051786532, 8788.39269658902, 307.0783460380258),
    (320.0, [3,4], 0.80, 0.0, 1219911.885996888,
     0.9865035641696666, 9816.185787641556, 557.6382807353906),
]

@testset "Public bubble points" begin
    for (T, ids, x1, k, P, y1, rhoL, rhoV) in BUBBLES
        x, m, sigma, epsilon, Mw, kij = inputs(ids, x1, k)
        b = bubble_point(T, x, m, sigma, epsilon, Mw, kij)
        @test b.converged
        @test abs(b.P_Pa - P) <= 0.005 * P + 1000.0
        @test abs(b.y_vapor[1] - y1) <= 0.001
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-12)
        @test all(t -> t > 0.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
        @test abs(b.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
        @test abs(b.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1

        if b.converged
            L = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, Mw, kij, "liquid")
            V = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, Mw, kij, "vapor")
            @test L.converged && V.converged
            for i in 1:2
                @test abs(log(x[i]) + L.lnphi[i] -
                          log(b.y_vapor[i]) - V.lnphi[i]) < 1e-7
            end
        end
    end
end

@testset "Identities, ordering, and validation" begin
    x, m, sigma, epsilon, Mw, kij = inputs([1,2], 0.37, 0.03)
    T, P = 298.15, 5.0e6
    s = evaluate_state(T, P, x, m, sigma, epsilon, Mw, kij, "stable")
    @test s.converged
    perm = [2, 1]
    t = evaluate_state(T, P, x[perm], m[perm], sigma[perm],
                       epsilon[perm], Mw[perm], kij[perm, perm], "stable")
    @test t.converged
    @test isapprox(s.rho_mol_m3, t.rho_mol_m3; rtol=1e-10)
    @test isapprox(s.lnphi, t.lnphi[perm]; rtol=1e-9, atol=1e-10)

    rho = s.rho_mol_m3
    h = rho * 1e-4
    pm = evaluate_pressure(T, rho - h, x, m, sigma, epsilon, kij)
    pp = evaluate_pressure(T, rho + h, x, m, sigma, epsilon, kij)
    derivative = (pp.Ares_J_mol - pm.Ares_J_mol) / (2.0 * h)
    @test isapprox(1.0 + rho * derivative / (R * T), s.Z;
                   rtol=1e-6, atol=1e-7)

    dt = 0.01
    am = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol /
         (R * (T - dt))
    ap = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol /
         (R * (T + dt))
    predicted_H = -R * T^2 * (ap - am) / (2.0 * dt) + R * T * (s.Z - 1.0)
    @test isapprox(predicted_H, s.Hres_J_mol; rtol=1e-6, atol=1e-5)

    zero = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0

    @test_throws ArgumentError evaluate_pressure(0.0, rho, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(T, -rho, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.3,0.3], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, [1.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, sigma, epsilon, [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, sigma, epsilon, Mw, kij, "stable")
    @test_throws ArgumentError evaluate_state(T, P, x, m, sigma, epsilon, Mw, kij, "unknown")
end