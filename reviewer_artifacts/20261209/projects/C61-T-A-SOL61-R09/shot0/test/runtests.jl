using Test
using TitanPCSAFT

const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0, sigma=3.7039, epsilon=150.03, mass=16.0425),
    (m=2.002, sigma=3.6184, epsilon=208.11, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.77, mass=86.1754),
)

function inputs(indices, interaction=0.0)
    c = [COMPONENTS[i] for i in indices]
    n = length(c)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return ([a.m for a in c], [a.sigma for a in c],
            [a.epsilon for a in c], [a.mass for a in c], k)
end

# Rounded supplied public rows: density, Z, Ares, Hres, Sres(T,rho).
const PURE_ROWS = (
    (1, 298.15, 1.0e6, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 298.15, 1.0e7, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 298.15, 1.0e6, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 298.15, 1.0e7, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 423.15, 1.0e6, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 423.15, 1.0e7, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 548.15, 1.0e6, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 548.15, 1.0e7, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
)

const MIXTURE_ROWS = (
    ((1, 2), 0.03, 298.15, 2.0e6, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1, 2), 0.03, 298.15, 8.0e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1, 2), 0.03, 298.15, 8.0e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1, 2), 0.03, 298.15, 8.0e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2, 3), 0.00, 423.15, 2.0e6, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2, 3), 0.00, 423.15, 8.0e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2, 3), 0.00, 423.15, 8.0e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2, 3), 0.00, 423.15, 8.0e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3, 4), 0.00, 548.15, 2.0e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3, 4), 0.00, 548.15, 8.0e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3, 4), 0.00, 548.15, 8.0e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3, 4), 0.00, 548.15, 8.0e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
)

function check_public(q, rho, z, a, h, s)
    @test q.converged
    @test isapprox(q.rho_mol_m3, rho; rtol=2.0e-4, atol=0.02)
    @test isapprox(q.Z, z; atol=6.0e-5)
    @test isapprox(q.Ares_J_mol, a; rtol=3.0e-4, atol=0.05)
    @test isapprox(q.Hres_J_mol, h; rtol=3.0e-4, atol=0.1)
    @test isapprox(q.Sres_J_mol_K, s; rtol=5.0e-4, atol=0.001)
end

@testset "Frozen homogeneous public references" begin
    for row in PURE_ROWS
        index, T, P, rho, z, a, h, s = row
        m, sigma, epsilon, mass, k = inputs((index,))
        q = evaluate_state(T, P, [1.0], m, sigma, epsilon, mass, k, "stable")
        check_public(q, rho, z, a, h, s)
    end
    for row in MIXTURE_ROWS
        indices, interaction, T, P, x1, rho, z, a, h, s = row
        m, sigma, epsilon, mass, k = inputs(indices, interaction)
        q = evaluate_state(T, P, [x1, 1.0 - x1],
                           m, sigma, epsilon, mass, k, "stable")
        check_public(q, rho, z, a, h, s)
    end
end

const PHI_ROWS = (
    ((1, 2), 0.03, 298.15, 2.0e6, 0.5, 0.9963840930005138, 0.9659449132277890),
    ((1, 2), 0.03, 298.15, 8.0e6, 0.25, 1.0085434844332986, 0.8681690282688149),
    ((1, 2), 0.03, 298.15, 8.0e6, 0.5, 0.9926169262072366, 0.8763960087998569),
    ((1, 2), 0.03, 298.15, 8.0e6, 0.75, 0.9842800975189221, 0.8886797414182882),
    ((2, 3), 0.0, 423.15, 2.0e6, 0.5, 1.0040696264200901, 0.9067117156274447),
    ((2, 3), 0.0, 423.15, 8.0e6, 0.25, 1.137034581456116, 0.6353221957889080),
)

@testset "Frozen fugacity references" begin
    for row in PHI_ROWS
        indices, interaction, T, P, x1, phi1, phi2 = row
        m, sigma, epsilon, mass, k = inputs(indices, interaction)
        q = evaluate_state(T, P, [x1, 1.0 - x1],
                           m, sigma, epsilon, mass, k, "stable")
        @test q.converged
        @test isapprox(exp(q.lnphi[1]), phi1; rtol=0.001, atol=1.0e-5)
        @test isapprox(exp(q.lnphi[2]), phi2; rtol=0.001, atol=1.0e-5)
    end
end

const BUBBLE_ROWS = (
    ((1, 2), 0.03, 110.0, 0.2, 472579.4669826363, 0.8243041722003566, 26193.1270746566, 566.9511016425),
    ((1, 2), 0.03, 110.0, 0.5, 852398.2826599112, 0.9179732310657825, 25429.6197921733, 1104.2535359385),
    ((1, 2), 0.03, 110.0, 0.8, 1181814.649573612, 0.9631577839247548, 23920.7129016618, 1657.1571345689),
    ((2, 3), 0.00, 230.0, 0.2, 1896717.7223157017, 0.9344545956945454, 14056.4066321456, 1111.4098042330),
    ((2, 3), 0.00, 230.0, 0.5, 4772200.340716228, 0.9575369907804114, 15309.8913205435, 3442.9827935900),
    ((2, 3), 0.00, 230.0, 0.65, 6287002.442730186, 0.9527438055981285, 15545.3200365138, 5413.7343866593),
    ((3, 4), 0.00, 320.0, 0.2, 303604.0263022044, 0.8587860522549415, 7852.1181291149, 120.0341202585),
    ((3, 4), 0.00, 320.0, 0.5, 730617.8159013254, 0.9560060517865320, 8788.3926965890, 307.0783460380),
    ((3, 4), 0.00, 320.0, 0.8, 1219911.885996888, 0.9865035641696666, 9816.1857876416, 557.6382807354),
)

@testset "Frozen bubble references and phase consistency" begin
    for row in BUBBLE_ROWS
        indices, interaction, T, x1, P, y1, rhol, rhov = row
        m, sigma, epsilon, mass, k = inputs(indices, interaction)
        x = [x1, 1.0 - x1]
        q = bubble_point(T, x, m, sigma, epsilon, mass, k)
        @test q.converged
        @test isapprox(q.P_Pa, P; rtol=0.005, atol=1000.0)
        @test isapprox(q.y_vapor[1], y1; atol=0.001)
        @test isapprox(sum(q.y_vapor), 1.0; atol=1.0e-14)
        @test isapprox(q.rho_liquid_mol_m3, rhol; rtol=0.005, atol=0.1)
        @test isapprox(q.rho_vapor_mol_m3, rhov; rtol=0.005, atol=0.1)
        @test q.rho_liquid_mol_m3 > q.rho_vapor_mol_m3 > 0.0
        l = evaluate_state(T, q.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(T, q.P_Pa, q.y_vapor,
                           m, sigma, epsilon, mass, k, "vapor")
        @test isapprox(l.rho_mol_m3, q.rho_liquid_mol_m3; rtol=1.0e-7)
        @test isapprox(v.rho_mol_m3, q.rho_vapor_mol_m3; rtol=1.0e-7)
        @test maximum(abs.(log.(x) + l.lnphi -
                           log.(q.y_vapor) - v.lnphi)) < 1.0e-7
    end
end

@testset "Thermodynamic identities, permutation, and validation" begin
    m, sigma, epsilon, mass, k = inputs((1, 2), 0.03)
    x = [0.3, 0.7]
    T, P = 298.15, 5.0e6
    q = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    fixed = evaluate_pressure(T, q.rho_mol_m3, x, m, sigma, epsilon, k)
    @test fixed.converged
    @test isapprox(fixed.P_Pa, P; rtol=1.0e-8)
    @test isapprox(fixed.Z, P / (R * T * q.rho_mol_m3); rtol=1.0e-8)
    @test isapprox(sum(x .* q.lnphi),
                   q.Gres_PT_J_mol / (R * T); atol=1.0e-11)
    @test isapprox(q.Sres_PT_J_mol_K - q.Sres_J_mol_K,
                   R * log(q.Z); atol=1.0e-12)
    @test isapprox(q.Hres_J_mol,
                   q.Ares_J_mol + T * q.Sres_J_mol_K +
                   R * T * (q.Z - 1.0); atol=1.0e-9)

    dt = T * 1.0e-5
    am = evaluate_pressure(T - dt, q.rho_mol_m3, x, m, sigma, epsilon, k)
    ap = evaluate_pressure(T + dt, q.rho_mol_m3, x, m, sigma, epsilon, k)
    @test isapprox(-(ap.Ares_J_mol - am.Ares_J_mol) / (2.0 * dt),
                   q.Sres_J_mol_K; rtol=1.0e-7, atol=1.0e-7)

    swapped = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
        reverse(epsilon), reverse(mass), k[[2, 1], [2, 1]], "stable")
    @test isapprox(swapped.rho_mol_m3, q.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(swapped.lnphi, reverse(q.lnphi); rtol=1.0e-9, atol=1.0e-10)

    dilute = evaluate_pressure(T, 1.0e-7, x, m, sigma, epsilon, k)
    @test isapprox(dilute.Z, 1.0; atol=1.0e-9)
    @test abs(dilute.Ares_J_mol) < 1.0e-5

    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, -1.0, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, 100.0, [0.3, 0.6], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, 100.0, [-0.1, 1.1], m, sigma, epsilon, k)
    @test_throws DimensionMismatch evaluate_pressure(T, 100.0, x, [1.0], sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, 100.0, x, m, sigma, epsilon, [0.0 0.03; 0.04 0.0])
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "unknown")
end