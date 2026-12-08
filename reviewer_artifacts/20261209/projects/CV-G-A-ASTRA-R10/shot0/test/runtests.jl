using Test
using PCSAFT

# Public values appear only in validation, never in the EOS implementation.
const COMPONENTS = Dict(
    "N2" => (1.2414, 3.2992, 89.223, 28.0134),
    "CH4" => (1.0000, 3.7039, 150.030, 16.0425),
    "propane" => (2.0020, 3.6184, 208.110, 44.0956),
    "hexane" => (3.0576, 3.7983, 236.770, 86.1754)
)

function parameters(names, interaction=0.0)
    rows = [COMPONENTS[name] for name in names]
    m = [row[1] for row in rows]
    sigma = [row[2] for row in rows]
    epsilon = [row[3] for row in rows]
    mass = [row[4] for row in rows]
    k = zeros(length(names), length(names))
    if length(names) == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    m, sigma, epsilon, mass, k
end

# names, T, P, x1, kij, density, Z, Ares, Hres, Sres(T,rho)
const PUBLIC_STATES = [
    (["N2"], 298.15, 1e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (["N2"], 298.15, 1e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (["CH4"], 298.15, 1e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (["CH4"], 298.15, 1e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (["propane"], 423.15, 1e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (["propane"], 423.15, 1e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (["hexane"], 548.15, 1e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (["hexane"], 548.15, 1e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (["N2", "CH4"], 298.15, 2e6, 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (["N2", "CH4"], 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (["N2", "CH4"], 298.15, 8e6, 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (["N2", "CH4"], 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (["CH4", "propane"], 423.15, 2e6, 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (["CH4", "propane"], 423.15, 8e6, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (["CH4", "propane"], 423.15, 8e6, 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (["CH4", "propane"], 423.15, 8e6, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (["propane", "hexane"], 548.15, 2e6, 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (["propane", "hexane"], 548.15, 8e6, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (["propane", "hexane"], 548.15, 8e6, 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (["propane", "hexane"], 548.15, 8e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public density and caloric references" begin
    for row in PUBLIC_STATES
        names, T, P, x1, interaction, rho, Z, A, H, S = row
        m, sigma, epsilon, mass, k = parameters(names, interaction)
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=0.001, atol=0.02)
        @test isapprox(s.Z, Z; rtol=0.001, atol=0.00006)
        @test isapprox(s.Ares_J_mol, A; rtol=0.002, atol=0.03)
        @test isapprox(s.Hres_J_mol, H; rtol=0.002, atol=0.1)
        @test isapprox(s.Sres_J_mol_K, S; rtol=0.002, atol=0.001)
        @test abs(s.pressure_residual) < 1e-8
        @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                       s.Gres_J_mol; rtol=1e-11, atol=1e-8)
        @test isapprox(R * T * sum(x .* s.lnphi),
                       s.Gres_J_mol; rtol=1e-11, atol=1e-8)
    end
end

const PUBLIC_PHI = [
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803)
]

@testset "Public fugacity references" begin
    for (index, phi1, phi2) in PUBLIC_PHI
        names, T, P, x1, interaction = PUBLIC_STATES[index][1:5]
        m, sigma, epsilon, mass, k = parameters(names, interaction)
        s = evaluate_state(T, P, [x1, 1.0-x1],
            m, sigma, epsilon, mass, k, "stable")
        @test s.converged
        phi = exp.(s.lnphi)
        @test abs(phi[1] - phi1) <= 0.001 * phi1 + 1e-5
        @test abs(phi[2] - phi2) <= 0.001 * phi2 + 1e-5
    end
end

const PUBLIC_BUBBLES = [
    (["N2", "CH4"], 110.0, 0.2, 0.03, 472579.46698263625,
        0.8243041722003566, 26193.127074656597, 566.9511016425299),
    (["N2", "CH4"], 110.0, 0.5, 0.03, 852398.2826599112,
        0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    (["N2", "CH4"], 110.0, 0.8, 0.03, 1181814.649573612,
        0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    (["CH4", "propane"], 230.0, 0.2, 0.0, 1896717.7223157017,
        0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    (["CH4", "propane"], 230.0, 0.5, 0.0, 4772200.340716228,
        0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    (["CH4", "propane"], 230.0, 0.65, 0.0, 6287002.442730186,
        0.9527438055981285, 15545.320036513773, 5413.734386659328),
    (["propane", "hexane"], 320.0, 0.2, 0.0, 303604.0263022044,
        0.8587860522549415, 7852.118129114919, 120.03412025846812),
    (["propane", "hexane"], 320.0, 0.5, 0.0, 730617.8159013254,
        0.956006051786532, 8788.39269658902, 307.0783460380258),
    (["propane", "hexane"], 320.0, 0.8, 0.0, 1219911.885996888,
        0.9865035641696666, 9816.185787641556, 557.6382807353906)
]

@testset "Public binary bubble references" begin
    for row in PUBLIC_BUBBLES
        names, T, x1, interaction, P, y1, rhoL, rhoV = row
        m, sigma, epsilon, mass, k = parameters(names, interaction)
        x = [x1, 1.0-x1]
        b = bubble_point(T, x, m, sigma, epsilon, mass, k)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test abs(sum(b.y_vapor) - 1.0) <= 1e-12
            @test all(v -> v > 0.0, b.y_vapor)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
            @test abs(b.rho_liquid_mol_m3-rhoL) <= 0.005*rhoL+0.1
            @test abs(b.rho_vapor_mol_m3-rhoV) <= 0.005*rhoV+0.1
            @test maximum(abs.(b.fugacity_log_residual)) < 1e-7
            pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x,
                m, sigma, epsilon, k)
            pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor,
                m, sigma, epsilon, k)
            @test isapprox(pl.P_Pa, b.P_Pa; rtol=1e-8, atol=1e-5)
            @test isapprox(pv.P_Pa, b.P_Pa; rtol=1e-8, atol=1e-5)
        end
    end
end

@testset "Thermodynamic derivatives and invariance" begin
    m, sigma, epsilon, mass, k = parameters(["N2", "CH4"], 0.03)
    x = [0.4, 0.6]
    T, P = 300.0, 5e6
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    @test s.converged
    rho = s.rho_mol_m3
    dt = 0.002
    ap = evaluate_pressure(T+dt, rho, x, m, sigma, epsilon, k).Ares_J_mol
    am = evaluate_pressure(T-dt, rho, x, m, sigma, epsilon, k).Ares_J_mol
    @test isapprox(-(ap-am)/(2dt), s.Sres_J_mol_K; rtol=1e-6, atol=1e-6)

    dr = rho * 1e-4
    ap = evaluate_pressure(T, rho+dr, x, m, sigma, epsilon, k).Ares_J_mol
    am = evaluate_pressure(T, rho-dr, x, m, sigma, epsilon, k).Ares_J_mol
    @test isapprox(1+rho*(ap-am)/(2dr*R*T), s.Z; rtol=1e-7, atol=1e-7)

    rev = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
        reverse(epsilon), reverse(mass), k[[2,1],[2,1]], "stable")
    @test isapprox(s.rho_mol_m3, rev.rho_mol_m3; rtol=1e-10)
    @test isapprox(s.lnphi, reverse(rev.lnphi); rtol=1e-9, atol=1e-10)

    zero_state = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    @test_throws ArgumentError evaluate_pressure(
        -1.0, rho, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(
        T, rho, [0.2, 0.3], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(
        T, rho, x, m, sigma, epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(
        T, 0.0, x, m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        T, P, x, m, sigma, epsilon, mass, k, "unknown")
end