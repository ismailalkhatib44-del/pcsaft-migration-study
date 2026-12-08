using Test
using PCSAFT

const COMPONENTS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mw=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mw=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mw=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mw=86.1754)
]

function parameters(indices, interaction=0.0)
    c = COMPONENTS[indices]
    n = length(c)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return ([v.m for v in c], [v.sigma for v in c],
            [v.epsilon for v in c], [v.mw for v in c], k)
end

# Disclosed public values are used only in tests, never in the EOS.
const STATE_REFERENCES = [
    (298.15, 1.0e6, [1], 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1.0e7, [1], 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1.0e6, [2], 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1.0e7, [2], 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1.0e6, [3], 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1.0e7, [3], 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1.0e6, [4], 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1.0e7, [4], 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2.0e6, [1, 2], 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8.0e6, [1, 2], 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8.0e6, [1, 2], 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8.0e6, [1, 2], 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2.0e6, [2, 3], 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8.0e6, [2, 3], 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8.0e6, [2, 3], 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8.0e6, [2, 3], 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2.0e6, [3, 4], 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8.0e6, [3, 4], 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8.0e6, [3, 4], 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8.0e6, [3, 4], 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Disclosed density and caloric references" begin
    for row in STATE_REFERENCES
        T, P, indices, x1, interaction, rho, Z, A, H, S = row
        m, sigma, epsilon, mw, k = parameters(indices, interaction)
        x = length(indices) == 1 ? [1.0] : [x1, 1.0 - x1]
        state = evaluate_state(T, P, x, m, sigma, epsilon, mw, k, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=2.0e-4, atol=0.02)
        @test isapprox(state.Z, Z; atol=8.0e-5)
        @test isapprox(state.Ares_J_mol, A; rtol=8.0e-4, atol=0.03)
        @test isapprox(state.Hres_J_mol, H; rtol=8.0e-4, atol=0.05)
        @test isapprox(state.Sres_J_mol_K, S; rtol=2.0e-3, atol=0.001)
        fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, k)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=2.0e-8)
        @test isapprox(sum(x .* state.lnphi),
                       state.Gres_J_mol / (R * T); atol=1.0e-10)
        @test isapprox(state.Hres_J_mol - state.Ares_J_mol -
                       R * T * (state.Z - 1.0),
                       T * state.Sres_J_mol_K; atol=1.0e-8)
    end
end

@testset "Disclosed fugacity references" begin
    rows = [
        (298.15, 2.0e6, [1, 2], 0.50, 0.03, [0.9963840930005138, 0.9659449132277890]),
        (298.15, 8.0e6, [1, 2], 0.25, 0.03, [1.0085434844332986, 0.8681690282688149]),
        (298.15, 8.0e6, [1, 2], 0.50, 0.03, [0.9926169262072366, 0.8763960087998569]),
        (298.15, 8.0e6, [1, 2], 0.75, 0.03, [0.9842800975189221, 0.8886797414182882]),
        (423.15, 2.0e6, [2, 3], 0.50, 0.0, [1.0040696264200901, 0.9067117156274447]),
        (423.15, 8.0e6, [2, 3], 0.25, 0.0, [1.1370345814561160, 0.6353221957889080])
    ]
    for (T, P, indices, x1, interaction, expected) in rows
        m, sigma, epsilon, mw, k = parameters(indices, interaction)
        state = evaluate_state(T, P, [x1, 1.0 - x1], m, sigma, epsilon, mw, k, "stable")
        @test state.converged
        for i in 1:2
            @test abs(state.phi[i] - expected[i]) <= 0.001 * expected[i] + 1.0e-5
        end
    end
end

@testset "Disclosed binary bubble references" begin
    rows = [
        (110.0, [1, 2], 0.2, 0.03, 472579.4669826363, 0.8243041722003566, 26193.1270746566, 566.9511016425),
        (110.0, [1, 2], 0.5, 0.03, 852398.2826599112, 0.9179732310657825, 25429.6197921733, 1104.2535359385),
        (110.0, [1, 2], 0.8, 0.03, 1181814.649573612, 0.9631577839247548, 23920.7129016618, 1657.1571345689),
        (230.0, [2, 3], 0.2, 0.0, 1896717.722315702, 0.9344545956945454, 14056.4066321456, 1111.4098042330),
        (230.0, [2, 3], 0.5, 0.0, 4772200.340716228, 0.9575369907804114, 15309.8913205435, 3442.9827935900),
        (230.0, [2, 3], 0.65, 0.0, 6287002.442730186, 0.9527438055981285, 15545.3200365138, 5413.7343866593),
        (320.0, [3, 4], 0.2, 0.0, 303604.0263022044, 0.8587860522549415, 7852.1181291149, 120.0341202585),
        (320.0, [3, 4], 0.5, 0.0, 730617.8159013254, 0.9560060517865320, 8788.3926965890, 307.0783460380),
        (320.0, [3, 4], 0.8, 0.0, 1219911.885996888, 0.9865035641696666, 9816.1857876416, 557.6382807354)
    ]
    for (T, indices, x1, interaction, P, y1, rhoL, rhoV) in rows
        m, sigma, epsilon, mw, k = parameters(indices, interaction)
        x = [x1, 1.0 - x1]
        result = bubble_point(T, x, m, sigma, epsilon, mw, k)
        @test result.converged
        if result.converged
            @test abs(result.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(result.y_vapor[1] - y1) <= 0.001
            @test abs(result.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
            @test abs(result.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
            @test isapprox(sum(result.y_vapor), 1.0; atol=1.0e-14)
            @test result.rho_liquid_mol_m3 > result.rho_vapor_mol_m3 > 0.0
            l = evaluate_pressure(T, result.rho_liquid_mol_m3, x, m, sigma, epsilon, k)
            v = evaluate_pressure(T, result.rho_vapor_mol_m3, result.y_vapor,
                                  m, sigma, epsilon, k)
            @test l.mechanically_stable && v.mechanically_stable
            @test isapprox(l.P_Pa, result.P_Pa; rtol=3.0e-8)
            @test isapprox(v.P_Pa, result.P_Pa; rtol=3.0e-8)
        end
    end
end

@testset "Parameterized thermodynamic derivatives and input validation" begin
    m = [1.37, 2.61]
    sigma = [3.42, 3.91]
    epsilon = [127.0, 229.0]
    mw = [25.0, 63.0]
    k = [0.0 0.017; 0.017 0.0]
    x = [0.37, 0.63]
    T = 387.0
    rho = 1700.0
    p = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    @test p.converged
    @test isapprox(p.P_Pa, rho * R * T * p.Z; rtol=1.0e-14)
    dr = rho * 1.0e-5
    ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, k).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, k).Ares_J_mol
    @test isapprox(p.Z, 1.0 + rho * (ap - am) / (2.0 * dr * R * T); rtol=1.0e-8)
    state = evaluate_state(T, p.P_Pa, x, m, sigma, epsilon, mw, k, "vapor")
    dt = T * 1.0e-5
    atp = evaluate_pressure(T + dt, state.rho_mol_m3, x, m, sigma, epsilon, k).Ares_J_mol / (R * (T + dt))
    atm = evaluate_pressure(T - dt, state.rho_mol_m3, x, m, sigma, epsilon, k).Ares_J_mol / (R * (T - dt))
    href = R * T * (-T * (atp - atm) / (2.0 * dt) + state.Z - 1.0)
    @test isapprox(state.Hres_J_mol, href; rtol=1.0e-8, atol=1.0e-5)

    dilute = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test dilute.P_Pa == 0.0
    @test dilute.Z == 1.0
    @test dilute.Ares_J_mol == 0.0
    @test_throws ArgumentError evaluate_pressure(0.0, rho, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, -1.0, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.2, 0.3], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [-0.2, 1.2], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, sigma, epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, sigma, epsilon, mw, k, "stable")
    @test_throws ArgumentError evaluate_state(T, p.P_Pa, x, m, sigma, epsilon, mw, k, "unknown")
end