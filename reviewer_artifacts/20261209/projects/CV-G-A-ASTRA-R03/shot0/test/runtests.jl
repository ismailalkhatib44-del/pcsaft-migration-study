using Test
using GrossPCSAFT

const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0, sigma=3.7039, epsilon=150.03, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.11, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.77, mass=86.1754),
)

function parameters(ids, interaction=0.0)
    comps = [COMPONENTS[i] for i in ids]
    n = length(ids)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return ([c.m for c in comps], [c.sigma for c in comps],
            [c.epsilon for c in comps], [c.mass for c in comps], k)
end

# Columns: T, P, component indices, x1, kij, rho, Z, Ares, Hres, Sres(T,rho).
const PUBLIC_STATES = (
    (298.15, 1e6, (1,), 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, (1,), 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, (2,), 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, (2,), 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, (3,), 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, (3,), 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, (4,), 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, (4,), 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, (1,2), 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, (1,2), 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, (1,2), 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, (1,2), 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, (2,3), 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, (2,3), 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, (2,3), 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, (2,3), 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, (3,4), 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, (3,4), 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, (3,4), 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, (3,4), 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
)

@testset "Public density and caloric reference rows" begin
    for row in PUBLIC_STATES
        T, P, ids, x1, interaction, rho, z, a, h, entropy = row
        m, sigma, epsilon, mass, k = parameters(ids, interaction)
        x = length(ids) == 1 ? [1.0] : [x1, 1 - x1]
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=1e-4, atol=0.02)
        @test isapprox(s.Z, z; atol=6e-5)
        @test isapprox(s.Ares_J_mol, a; rtol=3e-4, atol=0.05)
        @test isapprox(s.Hres_J_mol, h; rtol=3e-4, atol=0.5)
        @test isapprox(s.Sres_J_mol_K, entropy; rtol=5e-4, atol=0.003)
        p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
        @test isapprox(p.P_Pa, P; rtol=3e-8, atol=1e-5)
        @test isapprox(s.Z, P / (s.rho_mol_m3 * R * T); rtol=3e-8)
        @test isapprox(s.Hres_J_mol,
                       s.Ares_J_mol + T*s.Sres_J_mol_K + R*T*(s.Z-1);
                       rtol=1e-11, atol=1e-8)
        @test isapprox(s.Gres_TP_J_mol, R*T*sum(x .* s.lnphi);
                       rtol=1e-10, atol=1e-8)
    end
end

const PUBLIC_PHI = (
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803),
)

@testset "Public fugacity references" begin
    for (index, phi1, phi2) in PUBLIC_PHI
        row = PUBLIC_STATES[index]
        T, P, ids, x1, interaction = row[1:5]
        m, sigma, epsilon, mass, k = parameters(ids, interaction)
        s = evaluate_state(T, P, [x1, 1-x1], m, sigma, epsilon, mass, k, "stable")
        @test isapprox(exp(s.lnphi[1]), phi1; rtol=0.001, atol=1e-5)
        @test isapprox(exp(s.lnphi[2]), phi2; rtol=0.001, atol=1e-5)
    end
end

const PUBLIC_BUBBLES = (
    (110.0, (1,2), 0.2, 0.03, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
    (110.0, (1,2), 0.5, 0.03, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    (110.0, (1,2), 0.8, 0.03, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    (230.0, (2,3), 0.2, 0.0, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    (230.0, (2,3), 0.5, 0.0, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    (230.0, (2,3), 0.65, 0.0, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
    (320.0, (3,4), 0.2, 0.0, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
    (320.0, (3,4), 0.5, 0.0, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
    (320.0, (3,4), 0.8, 0.0, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906),
)

@testset "Public bubble references" begin
    for (T, ids, x1, interaction, P, y1, rhoL, rhoV) in PUBLIC_BUBBLES
        m, sigma, epsilon, mass, k = parameters(ids, interaction)
        x = [x1, 1-x1]
        b = bubble_point(T, x, m, sigma, epsilon, mass, k)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa-P) <= 0.005*P + 1000
            @test abs(b.y_vapor[1]-y1) <= 0.001
            @test abs(sum(b.y_vapor)-1) <= 1e-12
            @test abs(b.rho_liquid_mol_m3-rhoL) <= 0.005*rhoL + 0.1
            @test abs(b.rho_vapor_mol_m3-rhoV) <= 0.005*rhoV + 0.1
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
            @test b.fugacity_residual < 2e-7
            pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x, m, sigma, epsilon, k)
            pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor, m, sigma, epsilon, k)
            @test isapprox(pl.P_Pa, b.P_Pa; rtol=3e-8, atol=1e-5)
            @test isapprox(pv.P_Pa, b.P_Pa; rtol=3e-8, atol=1e-5)
        end
    end
end

@testset "Identities, arbitrary inputs, and input validation" begin
    m = [1.37, 2.46]
    sigma = [3.21, 3.91]
    epsilon = [143.7, 227.3]
    mass = [25.4, 63.2]
    k = [0.0 -0.015; -0.015 0.0]
    x = [0.36, 0.64]
    T = 380.0
    rho = 2400.0
    p = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    dr = rho * 1e-5
    ap = evaluate_pressure(T, rho+dr, x, m, sigma, epsilon, k).Ares_J_mol / (R*T)
    am = evaluate_pressure(T, rho-dr, x, m, sigma, epsilon, k).Ares_J_mol / (R*T)
    @test isapprox(p.Z, 1 + rho*(ap-am)/(2dr); rtol=2e-7, atol=1e-8)

    s = evaluate_state(T, p.P_Pa, x, m, sigma, epsilon, mass, k, "stable")
    dt = 0.002
    atp = evaluate_pressure(T+dt, s.rho_mol_m3, x, m, sigma, epsilon, k).Ares_J_mol / (R*(T+dt))
    atm = evaluate_pressure(T-dt, s.rho_mol_m3, x, m, sigma, epsilon, k).Ares_J_mol / (R*(T-dt))
    hfd = R*T*(-T*(atp-atm)/(2dt) + s.Z-1)
    @test isapprox(s.Hres_J_mol, hfd; rtol=2e-7, atol=1e-4)

    swapped = evaluate_state(T, p.P_Pa, reverse(x), reverse(m), reverse(sigma),
                             reverse(epsilon), reverse(mass), k, "stable")
    @test isapprox(s.rho_mol_m3, swapped.rho_mol_m3; rtol=1e-9)
    @test isapprox(s.lnphi, reverse(swapped.lnphi); rtol=1e-8, atol=1e-10)

    zero_state = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    @test_throws ArgumentError evaluate_pressure(0.0, rho, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, -1.0, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.3,0.3], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [-0.1,1.1], m, sigma, epsilon, k)
    @test_throws DimensionMismatch evaluate_pressure(T, rho, x, m, sigma[1:1], epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, sigma, epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(T, 1e5, x, m, sigma, epsilon, mass, k, "unknown")
end