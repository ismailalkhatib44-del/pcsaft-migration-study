using Test
using TitanPCSAFT

# Parameters and observations belong to the tests, never to the EOS.
const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(indices, interaction=0.0)
    cs = [COMPONENTS[i] for i in indices]
    n = length(cs)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return ([c.m for c in cs], [c.sigma for c in cs],
            [c.epsilon for c in cs], [c.mass for c in cs], k)
end

# indices, T/K, P/Pa, x1, kij, density, Z, Ares, Hres, Sres(T,rho)
const PUBLIC_STATES = [
    ((1,), 298.15, 1e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1,2), 298.15, 2e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1,2), 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1,2), 298.15, 8e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1,2), 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2,3), 423.15, 2e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2,3), 423.15, 8e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2,3), 423.15, 8e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2,3), 423.15, 8e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3,4), 548.15, 2e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3,4), 548.15, 8e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3,4), 548.15, 8e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3,4), 548.15, 8e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public density and caloric references" begin
    for row in PUBLIC_STATES
        ids, T, P, x1, interaction, rho, Z, A, H, S = row
        m, sigma, epsilon, mass, kij = parameters(ids, interaction)
        x = length(ids) == 1 ? [1.0] : [x1, 1 - x1]
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=2e-4, atol=0.02)
        @test isapprox(s.Z, Z; rtol=2e-4, atol=6e-5)
        @test isapprox(s.Ares_J_mol, A; rtol=5e-4, atol=0.05)
        @test isapprox(s.Hres_J_mol, H; rtol=3e-3, atol=0.5)
        @test isapprox(s.Sres_J_mol_K, S; rtol=3e-3, atol=0.003)
        p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test isapprox(p.P_Pa, P; rtol=1e-8, atol=1e-4)
        @test isapprox(s.Gres_J_mol,
                       s.Hres_J_mol - T * s.Sres_PT_J_mol_K;
                       rtol=1e-10, atol=1e-8)
        @test isapprox(s.Gres_J_mol / (R * T), sum(x .* s.lnphi);
                       rtol=1e-10, atol=1e-10)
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

@testset "Public fugacity references" begin
    for (index, phi1, phi2) in FUGACITY_REFERENCES
        row = PUBLIC_STATES[index]
        ids, T, P, x1, interaction = row[1:5]
        m, sigma, epsilon, mass, kij = parameters(ids, interaction)
        s = evaluate_state(T, P, [x1, 1-x1], m, sigma, epsilon,
                           mass, kij, "stable")
        @test abs(s.phi[1] - phi1) <= 0.001 * phi1 + 1e-5
        @test abs(s.phi[2] - phi2) <= 0.001 * phi2 + 1e-5
    end
end

# indices, T, x1, kij, pressure, y1, liquid density, vapor density
const BUBBLE_REFERENCES = [
    ((1,2), 110.0, 0.20, 0.03, 472579.46698263625,
     0.8243041722003566, 26193.127074656597, 566.9511016425299),
    ((1,2), 110.0, 0.50, 0.03, 852398.2826599112,
     0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    ((1,2), 110.0, 0.80, 0.03, 1181814.649573612,
     0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    ((2,3), 230.0, 0.20, 0.00, 1896717.7223157017,
     0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    ((2,3), 230.0, 0.50, 0.00, 4772200.340716228,
     0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    ((2,3), 230.0, 0.65, 0.00, 6287002.442730186,
     0.9527438055981285, 15545.320036513773, 5413.734386659328),
    ((3,4), 320.0, 0.20, 0.00, 303604.0263022044,
     0.8587860522549415, 7852.118129114919, 120.03412025846812),
    ((3,4), 320.0, 0.50, 0.00, 730617.8159013254,
     0.956006051786532, 8788.39269658902, 307.0783460380258),
    ((3,4), 320.0, 0.80, 0.00, 1219911.885996888,
     0.9865035641696666, 9816.185787641556, 557.6382807353906)
]

@testset "Public binary bubble references" begin
    for row in BUBBLE_REFERENCES
        ids, T, x1, interaction, P, y1, rhol, rhov = row
        m, sigma, epsilon, mass, kij = parameters(ids, interaction)
        x = [x1, 1-x1]
        b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
        @test b.converged
        @test abs(sum(b.y_vapor) - 1) < 1e-12
        @test all(v -> v > 0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
        @test abs(b.P_Pa - P) <= 0.005 * P + 1000
        @test abs(b.y_vapor[1] - y1) <= 0.001
        @test abs(b.rho_liquid_mol_m3 - rhol) <= 0.005 * rhol + 0.1
        @test abs(b.rho_vapor_mol_m3 - rhov) <= 0.005 * rhov + 0.1
        liquid = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon,
                                mass, kij, "liquid")
        vapor = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon,
                               mass, kij, "vapor")
        @test maximum(abs.(log.(x) .+ liquid.lnphi .-
                           log.(b.y_vapor) .- vapor.lnphi)) < 1e-7
    end
end

@testset "Thermodynamic derivatives and ordering" begin
    m, sigma, epsilon, mass, kij = parameters((2,3))
    x = [0.31, 0.69]
    T, rho = 410.0, 2600.0
    h = 1e-4 * rho
    aplus = evaluate_pressure(T, rho+h, x, m, sigma, epsilon, kij)
    aminus = evaluate_pressure(T, rho-h, x, m, sigma, epsilon, kij)
    center = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    zfd = 1 + rho * (aplus.Ares_J_mol - aminus.Ares_J_mol) /
                (2 * h * R * T)
    @test isapprox(center.Z, zfd; rtol=2e-7, atol=2e-7)

    s = evaluate_state(T, center.P_Pa, x, m, sigma, epsilon,
                       mass, kij, "stable")
    ht = T * 1e-4
    atp = evaluate_pressure(T+ht, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    atm = evaluate_pressure(T-ht, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    sfd = -(atp.Ares_J_mol - atm.Ares_J_mol) / (2 * ht)
    @test isapprox(s.Sres_J_mol_K, sfd; rtol=1e-6, atol=1e-6)

    order = [2, 1]
    reversed = evaluate_state(T, center.P_Pa, x[order], m[order],
                               sigma[order], epsilon[order], mass[order],
                               kij[order, order], "stable")
    @test isapprox(s.rho_mol_m3, reversed.rho_mol_m3; rtol=1e-10)
    @test isapprox(s.lnphi, reversed.lnphi[order]; rtol=1e-9, atol=1e-10)

    ideal = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test ideal.P_Pa == 0
    @test ideal.Z == 1
    @test ideal.Ares_J_mol == 0
end

@testset "Input rejection" begin
    m, sigma, epsilon, mass, kij = parameters((1,2), 0.03)
    @test_throws ArgumentError evaluate_state(
        0.0, 1e5, [0.5,0.5], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [0.5,0.5], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [0.4,0.4], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [-0.1,1.1], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [0.5,0.5], m, sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [0.5,0.5], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5,0.5], m, sigma, epsilon, [0.0 0.03; 0.02 0.0])
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [1.0], m, sigma, epsilon, kij)
end