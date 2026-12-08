using Test
using PCSAFT

const MM = [1.2414, 1.0, 2.0020, 3.0576]
const SS = [3.2992, 3.7039, 3.6184, 3.7983]
const EE = [89.223, 150.03, 208.11, 236.77]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

function fixture(indices, k=0.0)
    n = length(indices)
    kk = zeros(n, n)
    if n == 2
        kk[1, 2] = kk[2, 1] = k
    end
    return MM[indices], SS[indices], EE[indices], MW[indices], kk
end

# References belong only to tests; production evaluation is parameterized.
# Columns: indices, T, P, x1, kij, rho, Z, Ares, Hres, Sres(T,rho).
const PUBLIC_STATES = [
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
    ([3,4], 548.15, 8e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public homogeneous states" begin
    for row in PUBLIC_STATES
        ids, T, P, x1, k, rho, z, a, h, s = row
        m, sigma, epsilon, mw, kij = fixture(ids, k)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0-x1]
        q = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")
        @test q.converged
        @test isapprox(q.rho_mol_m3, rho; rtol=5e-4, atol=0.02)
        @test isapprox(q.Z, z; rtol=5e-4, atol=1e-4)
        @test isapprox(q.Ares_J_mol, a; rtol=1e-3, atol=0.03)
        @test isapprox(q.Hres_J_mol, h; rtol=1e-3, atol=0.1)
        @test isapprox(q.Sres_J_mol_K, s; rtol=1e-3, atol=0.001)
        check = evaluate_pressure(T, q.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test check.converged
        @test isapprox(check.P_Pa, P; rtol=3e-8)
    end
end

const FUGACITY = [
    (9, [0.99638409300051378, 0.96594491322778897]),
    (10, [1.0085434844332986, 0.86816902826881492]),
    (11, [0.99261692620723663, 0.87639600879985691]),
    (12, [0.98428009751892209, 0.8886797414182882]),
    (13, [1.0040696264200901, 0.90671171562744468]),
    (14, [1.137034581456116, 0.63532219578890803])
]

@testset "Public fugacity" begin
    for (id, phi) in FUGACITY
        ids, T, P, x1, k = PUBLIC_STATES[id][1:5]
        m, sigma, epsilon, mw, kij = fixture(ids, k)
        q = evaluate_state(T, P, [x1, 1-x1], m, sigma, epsilon, mw, kij, "stable")
        @test q.converged
        @test all(isapprox.(exp.(q.lnphi), phi; rtol=0.001, atol=1e-5))
    end
end

# indices, T, x1, kij, pressure, y1, liquid density, vapor density
const BUBBLES = [
    ([1,2], 110.0, 0.2, 0.03, 472579.46698263625, 0.8243041722003566,
     26193.127074656597, 566.9511016425299),
    ([1,2], 110.0, 0.5, 0.03, 852398.2826599112, 0.9179732310657825,
     25429.619792173275, 1104.2535359385286),
    ([1,2], 110.0, 0.8, 0.03, 1181814.649573612, 0.9631577839247548,
     23920.71290166181, 1657.1571345689167),
    ([2,3], 230.0, 0.2, 0.0, 1896717.7223157017, 0.9344545956945454,
     14056.40663214564, 1111.4098042329963),
    ([2,3], 230.0, 0.5, 0.0, 4772200.340716228, 0.9575369907804114,
     15309.891320543467, 3442.9827935899625),
    ([2,3], 230.0, 0.65, 0.0, 6287002.442730186, 0.9527438055981285,
     15545.320036513773, 5413.734386659328),
    ([3,4], 320.0, 0.2, 0.0, 303604.0263022044, 0.8587860522549415,
     7852.118129114919, 120.03412025846812),
    ([3,4], 320.0, 0.5, 0.0, 730617.8159013254, 0.956006051786532,
     8788.39269658902, 307.0783460380258),
    ([3,4], 320.0, 0.8, 0.0, 1219911.885996888, 0.9865035641696666,
     9816.185787641556, 557.6382807353906)
]

@testset "Public binary bubble points" begin
    for (ids, T, x1, k, P, y1, rl, rv) in BUBBLES
        m, sigma, epsilon, mw, kij = fixture(ids, k)
        x = [x1, 1-x1]
        b = bubble_point(T, x, m, sigma, epsilon, mw, kij)
        @test b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test all(b.y_vapor .>= 0.0)
        @test abs(b.P_Pa - P) <= 0.005 * P + 1000.0
        @test abs(b.y_vapor[1] - y1) <= 0.001
        @test abs(b.rho_liquid_mol_m3 - rl) <= 0.005 * rl + 0.1
        @test abs(b.rho_vapor_mol_m3 - rv) <= 0.005 * rv + 0.1
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mw, kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mw, kij, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) + l.lnphi -
                           log.(b.y_vapor) - v.lnphi)) < 1e-6
    end
end

@testset "Thermodynamic identities and component permutation" begin
    m, sigma, epsilon, mw, kij = fixture([2,3])
    T, P, x = 423.15, 8e6, [0.25, 0.75]
    q = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")
    rho = q.rho_mol_m3
    dr = rho * 1e-4
    ap = evaluate_pressure(T, rho+dr, x, m, sigma, epsilon, kij).Ares_J_mol
    am = evaluate_pressure(T, rho-dr, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(1 + rho * (ap-am)/(2dr*PCSAFT.R*T), q.Z; rtol=1e-6)

    dt = 0.003
    ap = evaluate_pressure(T+dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    am = evaluate_pressure(T-dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    derivative = (ap-am)/(2dt)
    @test isapprox(q.Sres_J_mol_K, -derivative; rtol=1e-6, atol=1e-7)
    @test isapprox(q.Hres_J_mol,
                   q.Ares_J_mol - T*derivative + PCSAFT.R*T*(q.Z-1);
                   rtol=1e-6)
    @test isapprox(q.Sres_TP_J_mol_K,
                   q.Sres_J_mol_K + PCSAFT.R*log(q.Z); atol=1e-10)
    @test isapprox(dot(x, q.lnphi),
                   q.Gres_J_mol/(PCSAFT.R*T); atol=1e-10)

    order = [2,1]
    swapped = evaluate_state(T, P, x[order], m[order], sigma[order],
                             epsilon[order], mw[order], kij[order,order], "stable")
    @test swapped.converged
    @test isapprox(swapped.rho_mol_m3, rho; rtol=1e-9)
    @test all(isapprox.(swapped.lnphi, q.lnphi[order]; atol=1e-9))
end

@testset "Limits, endpoints, and input validation" begin
    m, sigma, epsilon, mw, kij = fixture([1,2], 0.03)
    q = evaluate_pressure(298.15, 0.0, [0.5,0.5], m, sigma, epsilon, kij)
    @test q.converged
    @test q.P_Pa == 0.0 && q.Z == 1.0 && q.Ares_J_mol == 0.0
    dilute = evaluate_pressure(298.15, 1e-6, [0.5,0.5], m, sigma, epsilon, kij)
    @test abs(dilute.Z-1) < 1e-8

    endpoint = bubble_point(110.0, [0.0,1.0], m, sigma, epsilon, mw, kij)
    @test endpoint.converged
    @test endpoint.y_vapor == [0.0,1.0]
    @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3 > 0.0

    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, [0.5,0.5],
                                                  m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(298.15, -1.0, [0.5,0.5],
                                                  m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(298.15, 100.0, [0.2,0.2],
                                                  m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(298.15, 100.0, [-0.1,1.1],
                                                  m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(298.15, 100.0, [1.0],
                                                  m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(298.15, 100.0, [0.5,0.5],
                                                  m, sigma, epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(298.15, -1.0, [0.5,0.5],
                                               m, sigma, epsilon, mw, kij, "stable")
    @test_throws ArgumentError evaluate_state(298.15, 1e6, [0.5,0.5],
                                               m, sigma, epsilon, mw, kij, "unknown")
    @test_throws DomainError evaluate_pressure(298.15, 1e9, [0.5,0.5],
                                                m, sigma, epsilon, kij)
end