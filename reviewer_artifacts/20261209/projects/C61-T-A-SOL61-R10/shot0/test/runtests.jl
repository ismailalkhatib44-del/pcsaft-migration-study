using Test
using TitanPCSAFT

const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0, sigma=3.7039, epsilon=150.03, mass=16.0425),
    (m=2.002, sigma=3.6184, epsilon=208.11, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.77, mass=86.1754),
)

function parameters(indices, k=0.0)
    c = [COMPONENTS[i] for i in indices]
    n = length(c)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = kij[2, 1] = k
    end
    return (
        m=[a.m for a in c], sigma=[a.sigma for a in c],
        epsilon=[a.epsilon for a in c], mass=[a.mass for a in c], kij=kij,
    )
end

state(T, P, x, p, phase="stable") =
    evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.mass, p.kij, phase)

pressure(T, rho, x, p) =
    evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, p.kij)

@testset "Validation and dilute limit" begin
    p = parameters([1, 2], 0.03)
    @test_throws ArgumentError state(0, 1e5, [0.5, 0.5], p)
    @test_throws ArgumentError state(300, -1, [0.5, 0.5], p)
    @test_throws ArgumentError state(300, 1e5, [-0.1, 1.1], p)
    @test_throws ArgumentError state(300, 1e5, [0.3, 0.3], p)
    @test_throws ArgumentError state(300, 1e5, [1.0], p)
    @test_throws ArgumentError state(300, 1e5, [0.5, 0.5], p, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300, 10, [0.5, 0.5], p.m, p.sigma, p.epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws DomainError pressure(300, 1e8, [0.5, 0.5], p)
    s = state(300, 1e-2, [0.5, 0.5], p)
    @test s.converged
    @test isapprox(s.Z, 1; atol=1e-7)
    @test maximum(abs.(s.lnphi)) < 1e-7
    @test abs(s.Ares_J_mol) < 1e-4
    @test abs(s.Hres_J_mol) < 1e-4
end

# Frozen reference values are test data only; the implementation contains
# no compound database, case identifiers or reference-result lookup.
const PUBLIC_STATES = (
    ([1], 298.15, 1e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ([1], 298.15, 1e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ([2], 298.15, 1e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ([3], 423.15, 1e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ([4], 548.15, 1e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ([1, 2], 298.15, 2e6, 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ([1, 2], 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ([1, 2], 298.15, 8e6, 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ([1, 2], 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ([2, 3], 423.15, 2e6, 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ([2, 3], 423.15, 8e6, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ([2, 3], 423.15, 8e6, 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ([2, 3], 423.15, 8e6, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ([3, 4], 548.15, 2e6, 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ([3, 4], 548.15, 8e6, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ([3, 4], 548.15, 8e6, 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ([3, 4], 548.15, 8e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
)

@testset "Twenty disclosed state references" begin
    for (ids, T, P, x1, k, rho, Z, A, H, S) in PUBLIC_STATES
        p = parameters(ids, k)
        x = length(ids) == 1 ? [1.0] : [x1, 1 - x1]
        s = state(T, P, x, p)
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=0.001, atol=0.02)
        @test isapprox(s.Z, Z; rtol=0.001, atol=6e-5)
        @test isapprox(s.Ares_J_mol, A; rtol=0.002, atol=0.1)
        @test isapprox(s.Hres_J_mol, H; rtol=0.002, atol=0.2)
        @test isapprox(s.Sres_J_mol_K, S; rtol=0.003, atol=0.002)
        q = pressure(T, s.rho_mol_m3, x, p)
        @test q.converged
        @test isapprox(q.P_Pa, P; rtol=2e-8, atol=1e-5)
        @test isapprox(q.Ares_J_mol, s.Ares_J_mol; rtol=1e-12)
    end
end

const FUGACITY = (
    ([1, 2], 298.15, 2e6, 0.5, 0.03, [0.99638409300051378, 0.96594491322778897]),
    ([1, 2], 298.15, 8e6, 0.25, 0.03, [1.0085434844332986, 0.86816902826881492]),
    ([1, 2], 298.15, 8e6, 0.5, 0.03, [0.99261692620723663, 0.87639600879985691]),
    ([1, 2], 298.15, 8e6, 0.75, 0.03, [0.98428009751892209, 0.8886797414182882]),
    ([2, 3], 423.15, 2e6, 0.5, 0.0, [1.0040696264200901, 0.90671171562744468]),
    ([2, 3], 423.15, 8e6, 0.25, 0.0, [1.137034581456116, 0.63532219578890803]),
)

@testset "Disclosed fugacity references" begin
    for (ids, T, P, x1, k, expected) in FUGACITY
        p = parameters(ids, k)
        s = state(T, P, [x1, 1 - x1], p)
        @test s.converged
        for i in 1:2
            @test abs(s.phi[i] - expected[i]) <= 0.001 * expected[i] + 1e-5
        end
    end
end

@testset "Thermodynamic identities, parameterization and component order" begin
    p = parameters([1, 2], 0.03)
    x = [0.37, 0.63]
    T = 287.0
    s = state(T, 3.2e6, x, p)
    @test s.converged
    rho = s.rho_mol_m3
    hT = 0.01
    am = pressure(T - hT, rho, x, p).Ares_J_mol
    ap = pressure(T + hT, rho, x, p).Ares_J_mol
    aT = (ap - am) / (2 * hT)
    @test isapprox(s.Sres_J_mol_K, -aT; rtol=2e-6, atol=1e-7)
    @test isapprox(s.Hres_J_mol,
        s.Ares_J_mol - T * aT + R * T * (s.Z - 1); rtol=2e-6)
    @test isapprox(s.Gres_J_mol,
        s.Hres_J_mol - T * s.Sres_PT_J_mol_K; rtol=1e-12, atol=1e-9)
    @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T);
                   rtol=1e-12, atol=1e-12)

    hrho = rho * 1e-5
    arhop = pressure(T, rho + hrho, x, p).Ares_J_mol / (R * T)
    arhom = pressure(T, rho - hrho, x, p).Ares_J_mol / (R * T)
    @test isapprox(s.Z - 1, rho * (arhop - arhom) / (2 * hrho);
                   rtol=2e-7, atol=1e-9)

    reversed = parameters([2, 1], 0.03)
    sr = state(T, 3.2e6, reverse(x), reversed)
    @test sr.converged
    @test isapprox(sr.rho_mol_m3, rho; rtol=1e-12)
    @test isapprox(sr.lnphi, reverse(s.lnphi); rtol=1e-11, atol=1e-12)

    arbitrary = (
        m=[0.93, 2.73], sigma=[3.46, 3.91], epsilon=[121.7, 221.2],
        mass=[40.3, 73.8], kij=[0.0 -0.017; -0.017 0.0],
    )
    sa = state(411.2, 4.7e6, [0.41, 0.59], arbitrary)
    @test sa.converged
    @test isapprox(pressure(411.2, sa.rho_mol_m3, [0.41, 0.59], arbitrary).P_Pa,
                   4.7e6; rtol=2e-8)
end

const BUBBLES = (
    ([1, 2], 110.0, 0.2, 0.03, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
    ([1, 2], 110.0, 0.5, 0.03, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    ([1, 2], 110.0, 0.8, 0.03, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    ([2, 3], 230.0, 0.2, 0.0, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    ([2, 3], 230.0, 0.5, 0.0, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    ([2, 3], 230.0, 0.65, 0.0, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
    ([3, 4], 320.0, 0.2, 0.0, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
    ([3, 4], 320.0, 0.5, 0.0, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
    ([3, 4], 320.0, 0.8, 0.0, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906),
)

@testset "Nine disclosed bubble references" begin
    for (ids, T, x1, k, expectedP, expectedY, expectedL, expectedV) in BUBBLES
        p = parameters(ids, k)
        x = [x1, 1 - x1]
        b = bubble_point(T, x, p.m, p.sigma, p.epsilon, p.mass, p.kij)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - expectedP) <= 0.005 * expectedP + 1000
            @test abs(b.y_vapor[1] - expectedY) <= 0.001
            @test abs(b.rho_liquid_mol_m3 - expectedL) <= 0.005 * expectedL + 0.1
            @test abs(b.rho_vapor_mol_m3 - expectedV) <= 0.005 * expectedV + 0.1
            @test isapprox(sum(b.y_vapor), 1.0; atol=2e-15)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
            liquid = state(T, b.P_Pa, x, p, "liquid")
            vapor = state(T, b.P_Pa, b.y_vapor, p, "vapor")
            @test liquid.converged && vapor.converged
            @test maximum(abs.(log.(x) .+ liquid.lnphi .-
                                log.(b.y_vapor) .- vapor.lnphi)) < 1e-6
        end
    end
end

@testset "Source example and pure saturation endpoint" begin
    p = parameters([1, 2], 0.03)
    x = [0.2, 0.8]
    l = state(90.0, 1.5e5, x, p, "liquid")
    v = state(90.0, 1.5e5, x, p, "vapor")
    @test l.converged && v.converged
    @test l.rho_mol_m3 > v.rho_mol_m3
    b = bubble_point(110.0, [0.0, 1.0],
                     p.m, p.sigma, p.epsilon, p.mass, p.kij)
    @test b.converged
    @test b.y_vapor == [0.0, 1.0]
    @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
end