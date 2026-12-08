using Test
using TitanPCSAFT

# Public data are validation fixtures only; the implementation never reads them.
const PARAMETERS = (
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770)
)

function inputs(ids, x1, interaction)
    rows = [PARAMETERS[i] for i in ids]
    mw = [r[1] for r in rows]
    m = [r[2] for r in rows]
    sigma = [r[3] for r in rows]
    epsilon = [r[4] for r in rows]
    x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
    kij = zeros(length(ids), length(ids))
    if length(ids) == 2
        kij[1, 2] = kij[2, 1] = interaction
    end
    x, m, sigma, epsilon, mw, kij
end

# ids, T, P, x1, kij, molar density, Ares, Hres, Sres(T,rho)
const PUBLIC_STATES = [
    ((1,), 298.15, 1.0e6, 1.0, 0.0, 404.64, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1.0e7, 1.0, 0.0, 4062.73, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1.0e6, 1.0, 0.0, 411.07, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1.0e7, 1.0, 0.0, 4815.90, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1.0e6, 1.0, 0.0, 301.06, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1.0e7, 1.0, 0.0, 5864.61, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1.0e6, 1.0, 0.0, 243.31, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1.0e7, 1.0, 0.0, 4475.52, -5208.2323, -17111.90, -17.4778),
    ((1,2), 298.15, 2.0e6, 0.5, 0.03, 822.09, -47.8709, -216.35, -0.4103),
    ((1,2), 298.15, 8.0e6, 0.25, 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
    ((1,2), 298.15, 8.0e6, 0.5, 0.03, 3431.49, -177.2957, -837.18, -1.7182),
    ((1,2), 298.15, 8.0e6, 0.75, 0.03, 3333.73, -103.8937, -651.16, -1.5698),
    ((2,3), 423.15, 2.0e6, 0.5, 0.0, 596.37, -169.1060, -580.44, -0.5830),
    ((2,3), 423.15, 8.0e6, 0.25, 0.0, 3259.66, -1287.0971, -4100.81, -4.1349),
    ((2,3), 423.15, 8.0e6, 0.5, 0.0, 2751.76, -706.2933, -2441.60, -2.6569),
    ((2,3), 423.15, 8.0e6, 0.75, 0.0, 2483.84, -339.8320, -1374.14, -1.7414),
    ((3,4), 548.15, 2.0e6, 0.5, 0.0, 491.64, -512.7661, -1676.75, -1.2304),
    ((3,4), 548.15, 8.0e6, 0.25, 0.0, 3525.82, -3623.4371, -11748.81, -10.6481),
    ((3,4), 548.15, 8.0e6, 0.5, 0.0, 2820.63, -2363.0848, -7785.79, -6.7525),
    ((3,4), 548.15, 8.0e6, 0.75, 0.0, 2363.49, -1472.5881, -5068.77, -4.4211)
]

@testset "Public homogeneous states and thermodynamic identities" begin
    for row in PUBLIC_STATES
        ids, T, P, x1, k, rho, A, H, S = row
        x, m, sigma, epsilon, mw, kij = inputs(ids, x1, k)
        s = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=1.0e-4, atol=0.02)
        @test isapprox(s.Ares_J_mol, A; rtol=2.0e-4, atol=0.01)
        @test isapprox(s.Hres_J_mol, H; rtol=5.0e-4, atol=0.1)
        @test isapprox(s.Sres_J_mol_K, S; rtol=2.0e-3, atol=0.003)
        @test isapprox(s.Z, P / (s.rho_mol_m3 * R * T); rtol=2.0e-8)
        p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test p.converged
        @test isapprox(p.P_Pa, P; rtol=2.0e-8)
        @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol=1.0e-12)
        @test isapprox(s.Hres_J_mol,
            s.Ares_J_mol + T * s.Sres_J_mol_K + R * T * (s.Z - 1.0);
            atol=1.0e-8)
        @test isapprox(s.Gres_J_mol,
            s.Ares_J_mol + R * T * (s.Z - 1.0 - log(s.Z)); atol=1.0e-8)
    end
end

const PHI_REFERENCES = [
    (9, 0.9963840930005138, 0.9659449132277890),
    (10, 1.0085434844332986, 0.8681690282688149),
    (11, 0.9926169262072366, 0.8763960087998569),
    (12, 0.9842800975189221, 0.8886797414182882),
    (13, 1.0040696264200901, 0.9067117156274447),
    (14, 1.1370345814561160, 0.6353221957889080)
]

@testset "Public fugacities" begin
    for (index, phi1, phi2) in PHI_REFERENCES
        ids, T, P, x1, k = PUBLIC_STATES[index][1:5]
        x, m, sigma, epsilon, mw, kij = inputs(ids, x1, k)
        s = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")
        @test isapprox(exp(s.lnphi[1]), phi1; rtol=0.001, atol=1.0e-5)
        @test isapprox(exp(s.lnphi[2]), phi2; rtol=0.001, atol=1.0e-5)
    end
end

# ids, T, x1, kij, pressure, y1, liquid density, vapor density
const BUBBLES = [
    ((1,2), 110.0, 0.2, 0.03, 472579.4669826363,
     0.8243041722003566, 26193.1270746566, 566.9511016425),
    ((1,2), 110.0, 0.5, 0.03, 852398.2826599112,
     0.9179732310657825, 25429.6197921733, 1104.2535359385),
    ((1,2), 110.0, 0.8, 0.03, 1181814.6495736120,
     0.9631577839247548, 23920.7129016618, 1657.1571345689),
    ((2,3), 230.0, 0.2, 0.0, 1896717.7223157017,
     0.9344545956945454, 14056.4066321456, 1111.4098042330),
    ((2,3), 230.0, 0.5, 0.0, 4772200.3407162280,
     0.9575369907804114, 15309.8913205435, 3442.9827935900),
    ((2,3), 230.0, 0.65, 0.0, 6287002.4427301860,
     0.9527438055981285, 15545.3200365138, 5413.7343866593),
    ((3,4), 320.0, 0.2, 0.0, 303604.0263022044,
     0.8587860522549415, 7852.1181291149, 120.0341202585),
    ((3,4), 320.0, 0.5, 0.0, 730617.8159013254,
     0.9560060517865320, 8788.3926965890, 307.0783460380),
    ((3,4), 320.0, 0.8, 0.0, 1219911.8859968880,
     0.9865035641696666, 9816.1857876416, 557.6382807354)
]

@testset "Public binary bubble points" begin
    for (ids, T, x1, k, P, y1, rhoL, rhoV) in BUBBLES
        x, m, sigma, epsilon, mw, kij = inputs(ids, x1, k)
        b = bubble_point(T, x, m, sigma, epsilon, mw, kij)
        @test b.converged
        if b.converged
            @test isapprox(b.P_Pa, P; rtol=0.005, atol=1000.0)
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
            @test all(z -> z > 0.0, b.y_vapor)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
            @test isapprox(b.rho_liquid_mol_m3, rhoL; rtol=0.005, atol=0.1)
            @test isapprox(b.rho_vapor_mol_m3, rhoV; rtol=0.005, atol=0.1)
            l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mw, kij, "liquid")
            v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mw, kij, "vapor")
            residual = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
            @test maximum(abs.(residual)) < 1.0e-6
        end
    end
end

@testset "Parameterized invariants and invalid inputs" begin
    x = [0.37, 0.63]
    m = [1.17, 2.43]
    sigma = [3.21, 3.87]
    epsilon = [103.0, 219.0]
    mw = [25.0, 61.0]
    kij = [0.0 0.017; 0.017 0.0]
    T = 397.0
    P = 3.2e6
    s = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")
    order = [2, 1]
    t = evaluate_state(T, P, x[order], m[order], sigma[order],
                       epsilon[order], mw[order], kij[order, order], "stable")
    @test isapprox(s.rho_mol_m3, t.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(s.lnphi, t.lnphi[order]; rtol=1.0e-9, atol=1.0e-10)

    h = s.rho_mol_m3 * 1.0e-5
    am = evaluate_pressure(T, s.rho_mol_m3 - h, x, m, sigma, epsilon, kij).Ares_J_mol
    ap = evaluate_pressure(T, s.rho_mol_m3 + h, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(1.0 + s.rho_mol_m3 * (ap - am) / (2.0 * h * R * T),
                   s.Z; rtol=1.0e-7)

    ht = T * 1.0e-5
    am = evaluate_pressure(T - ht, s.rho_mol_m3, x, m, sigma, epsilon, kij).Ares_J_mol
    ap = evaluate_pressure(T + ht, s.rho_mol_m3, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(-(ap - am) / (2.0 * ht), s.Sres_J_mol_K;
                   rtol=1.0e-7, atol=1.0e-7)

    dilute = evaluate_state(300.0, 0.01, x, m, sigma, epsilon, mw, kij, "stable")
    @test abs(dilute.Z - 1.0) < 1.0e-7
    @test maximum(abs.(dilute.lnphi)) < 1.0e-7

    @test_throws ArgumentError evaluate_state(0.0, P, x, m, sigma, epsilon, mw, kij, "stable")
    @test_throws ArgumentError evaluate_state(T, -P, x, m, sigma, epsilon, mw, kij, "stable")
    @test_throws ArgumentError evaluate_state(T, P, [0.2, 0.2], m, sigma, epsilon, mw, kij, "stable")
    @test_throws ArgumentError evaluate_state(T, P, x, m[1:1], sigma, epsilon, mw, kij, "stable")
    @test_throws ArgumentError evaluate_state(T, P, x, m, sigma, epsilon, mw,
                                               [0.0 0.1; 0.2 0.0], "stable")
    @test_throws ArgumentError evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(T, -1.0, x, m, sigma, epsilon, kij)
end