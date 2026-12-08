using Test
using PCSAFT

const SEGMENTS = [1.2414, 1.0000, 2.0020, 3.0576]
const DIAMETERS = [3.2992, 3.7039, 3.6184, 3.7983]
const ENERGIES = [89.223, 150.030, 208.110, 236.770]
const MASSES = [28.0134, 16.0425, 44.0956, 86.1754]

function parameters(ids, k=0.0)
    n = length(ids)
    K = zeros(n, n)
    if n == 2
        K[1, 2] = K[2, 1] = k
    end
    return SEGMENTS[ids], DIAMETERS[ids], ENERGIES[ids], MASSES[ids], K
end

# Supplied public reference rows, used only by tests.
# T, P, x1, component indices, density, Z, Ares, Hres, Sres(T,rho).
const PUBLIC = [
    (298.15, 1e6, 1.0, [1], 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, 1.0, [1], 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, 1.0, [2], 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, 1.0, [2], 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, 1.0, [3], 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, 1.0, [3], 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, 1.0, [4], 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, 1.0, [4], 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, 0.50, [1, 2], 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, 0.25, [1, 2], 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, 0.50, [1, 2], 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, 0.75, [1, 2], 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, 0.50, [2, 3], 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, 0.25, [2, 3], 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, 0.50, [2, 3], 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, 0.75, [2, 3], 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, 0.50, [3, 4], 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, 0.25, [3, 4], 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, 0.50, [3, 4], 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, 0.75, [3, 4], 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public density, compressibility, and caloric references" begin
    for row in PUBLIC
        T, P, x1, ids, rho, Z, A, H, S = row
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        k = ids == [1, 2] ? 0.03 : 0.0
        m, sigma, epsilon, mass, K = parameters(ids, k)
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=5e-4, atol=0.02)
        @test isapprox(s.Z, Z; rtol=2e-4, atol=6e-5)
        @test isapprox(s.Ares_J_mol, A; rtol=1e-3, atol=0.02)
        @test isapprox(s.Hres_J_mol, H; rtol=1e-3, atol=0.05)
        @test isapprox(s.Sres_J_mol_K, S; rtol=1e-3, atol=0.003)
        @test all(isfinite, s.lnphi)
        p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, K)
        @test p.converged
        @test isapprox(p.P_Pa, P; rtol=3e-9)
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

@testset "Public fugacity references" begin
    for (index, expected) in FUGACITY
        T, P, x1, ids = PUBLIC[index][1:4]
        m, sigma, epsilon, mass, K =
            parameters(ids, ids == [1, 2] ? 0.03 : 0.0)
        s = evaluate_state(T, P, [x1, 1.0 - x1],
                           m, sigma, epsilon, mass, K, "stable")
        @test all(abs.(exp.(s.lnphi) - expected) .<=
                  0.001 .* expected .+ 1e-5)
    end
end

const BUBBLES = [
    (110.0, [1, 2], 0.20, 0.03, 472579.46698263625,
     0.8243041722003566, 26193.127074656597, 566.9511016425299),
    (110.0, [1, 2], 0.50, 0.03, 852398.2826599112,
     0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    (110.0, [1, 2], 0.80, 0.03, 1181814.649573612,
     0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    (230.0, [2, 3], 0.20, 0.0, 1896717.7223157017,
     0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    (230.0, [2, 3], 0.50, 0.0, 4772200.340716228,
     0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    (230.0, [2, 3], 0.65, 0.0, 6287002.442730186,
     0.9527438055981285, 15545.320036513773, 5413.734386659328),
    (320.0, [3, 4], 0.20, 0.0, 303604.0263022044,
     0.8587860522549415, 7852.118129114919, 120.03412025846812),
    (320.0, [3, 4], 0.50, 0.0, 730617.8159013254,
     0.956006051786532, 8788.39269658902, 307.0783460380258),
    (320.0, [3, 4], 0.80, 0.0, 1219911.885996888,
     0.9865035641696666, 9816.185787641556, 557.6382807353906)
]

@testset "Public binary bubble references" begin
    for (T, ids, x1, k, P, y1, rhol, rhov) in BUBBLES
        m, sigma, epsilon, mass, K = parameters(ids, k)
        x = [x1, 1.0 - x1]
        b = bubble_point(T, x, m, sigma, epsilon, mass, K)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
            @test abs(b.rho_liquid_mol_m3 - rhol) <= 0.005 * rhol + 0.1
            @test abs(b.rho_vapor_mol_m3 - rhov) <= 0.005 * rhov + 0.1
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
            liquid = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon,
                                    mass, K, "liquid")
            vapor = evaluate_state(T, b.P_Pa, b.y_vapor,
                                   m, sigma, epsilon, mass, K, "vapor")
            equality = log.(x) + liquid.lnphi -
                       log.(b.y_vapor) - vapor.lnphi
            @test maximum(abs, equality) < 2e-6
        end
    end
end

@testset "Independent derivatives and conventions" begin
    T, P, x = 298.15, 8e6, [0.35, 0.65]
    m, sigma, epsilon, mass, K = parameters([1, 2], 0.03)
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")
    rho = s.rho_mol_m3
    ar(t, r, composition) =
        evaluate_pressure(t, r, composition, m, sigma, epsilon, K).Ares_J_mol /
        (PCSAFT.R * t)

    dr = rho * 1e-4
    da_dr = (ar(T, rho - 2dr, x) - 8ar(T, rho - dr, x) +
             8ar(T, rho + dr, x) - ar(T, rho + 2dr, x)) / (12dr)
    @test isapprox(1.0 + rho * da_dr, s.Z; rtol=1e-7, atol=1e-8)

    dt = T * 1e-4
    da_dt = (ar(T - 2dt, rho, x) - 8ar(T - dt, rho, x) +
             8ar(T + dt, rho, x) - ar(T + 2dt, rho, x)) / (12dt)
    h = PCSAFT.R * T * (-T * da_dt + s.Z - 1.0)
    @test isapprox(h, s.Hres_J_mol; rtol=1e-7, atol=1e-5)

    # Differentiate total residual Helmholtz energy with respect to
    # component mole numbers, holding temperature and volume fixed.
    dn = 1e-5
    for k in 1:2
        function total_a(delta)
            amounts = copy(x)
            amounts[k] += delta
            N = sum(amounts)
            return N * ar(T, rho * N, amounts / N)
        end
        mu = (total_a(-2dn) - 8total_a(-dn) +
              8total_a(dn) - total_a(2dn)) / (12dn)
        @test isapprox(mu, s.lnphi[k] + log(s.Z);
                       rtol=1e-7, atol=1e-8)
    end

    @test isapprox(s.Gres_TP_J_mol,
                   s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
                   atol=1e-9, rtol=1e-12)
    @test isapprox(s.Gres_TP_J_mol,
                   PCSAFT.R * T * sum(x .* s.lnphi);
                   atol=1e-9, rtol=1e-12)

    permutation = [2, 1]
    reversed = evaluate_state(T, P, x[permutation], m[permutation],
                              sigma[permutation], epsilon[permutation],
                              mass[permutation], K[permutation, permutation],
                              "stable")
    @test isapprox(reversed.rho_mol_m3, rho; rtol=1e-11)
    @test isapprox(reversed.lnphi, s.lnphi[permutation]; rtol=1e-10)

    ideal = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, K)
    @test ideal.P_Pa == 0.0
    @test ideal.Z == 1.0
    @test ideal.Ares_J_mol == 0.0
end

@testset "Branches and input validation" begin
    m, sigma, epsilon, mass, K = parameters([2])
    vapor = evaluate_state(150.0, 1e6, [1.0], m, sigma, epsilon,
                           mass, K, "vapor")
    liquid = evaluate_state(150.0, 1e6, [1.0], m, sigma, epsilon,
                            mass, K, "liquid")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3

    @test_throws ArgumentError evaluate_state(
        0.0, 1e5, [1.0], m, sigma, epsilon, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, -1e5, [1.0], m, sigma, epsilon, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [0.9], m, sigma, epsilon, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], m, sigma, epsilon, mass, K, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], m, sigma, epsilon, zeros(2, 2))
end