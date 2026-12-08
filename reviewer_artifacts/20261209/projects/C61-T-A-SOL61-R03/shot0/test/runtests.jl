using Test
using TitanPCSAFT

const COMPONENTS = (
    (m = 1.2414, sigma = 3.2992, epsilon = 89.223, mass = 28.0134),
    (m = 1.0000, sigma = 3.7039, epsilon = 150.030, mass = 16.0425),
    (m = 2.0020, sigma = 3.6184, epsilon = 208.110, mass = 44.0956),
    (m = 3.0576, sigma = 3.7983, epsilon = 236.770, mass = 86.1754)
)

function inputs(i, j, x1, interaction)
    indices = j == 0 ? [i] : [i, j]
    cs = [COMPONENTS[k] for k in indices]
    x = j == 0 ? [1.0] : [x1, 1.0 - x1]
    m = [c.m for c in cs]
    sigma = [c.sigma for c in cs]
    epsilon = [c.epsilon for c in cs]
    mass = [c.mass for c in cs]
    kij = j == 0 ? zeros(1, 1) : [0.0 interaction; interaction 0.0]
    x, m, sigma, epsilon, mass, kij
end

# Supplied rounded public rows: component indices, T, P, x1, kij,
# density, Z, Ares, Hres, and same-density residual entropy.
const PUBLIC_STATES = [
    (1, 0, 298.15, 1e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2e6, 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8e6, 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2e6, 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8e6, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8e6, 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8e6, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2e6, 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8e6, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8e6, 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public density, Z, and caloric references" begin
    for row in PUBLIC_STATES
        i, j, T, P, x1, k, density, Z, A, H, S = row
        x, m, sigma, epsilon, mass, kij = inputs(i, j, x1, k)
        state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, density; rtol = 3e-4, atol = 0.02)
        @test isapprox(state.Z, Z; rtol = 3e-4, atol = 6e-5)
        @test isapprox(state.Ares_J_mol, A; rtol = 3e-4, atol = 0.02)
        @test isapprox(state.Hres_J_mol, H; rtol = 5e-4, atol = 0.1)
        @test isapprox(state.Sres_J_mol_K, S; rtol = 5e-4, atol = 0.003)
        pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test pressure.converged
        @test isapprox(pressure.P_Pa, P; rtol = 1e-7)
        @test isapprox(
            state.Gres_PT_J_mol,
            state.Hres_J_mol - T * state.Sres_PT_J_mol_K;
            rtol = 1e-11, atol = 1e-9
        )
        @test isapprox(
            sum(x .* state.lnphi),
            state.Gres_PT_J_mol / (R * T);
            rtol = 1e-10, atol = 1e-12
        )
    end
end

const FUGACITY_ROWS = [
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803)
]

@testset "Public component fugacities" begin
    for (index, phi1, phi2) in FUGACITY_ROWS
        row = PUBLIC_STATES[index]
        i, j, T, P, x1, k = row[1:6]
        x, m, sigma, epsilon, mass, kij = inputs(i, j, x1, k)
        state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        for (actual, expected) in zip(exp.(state.lnphi), [phi1, phi2])
            @test abs(actual - expected) <= 0.001 * abs(expected) + 1e-5
        end
    end
end

const BUBBLE_ROWS = [
    (1, 2, 110.0, 0.2, 0.03, 472579.46698263625, 0.8243041722003566,
     26193.127074656597, 566.9511016425299),
    (1, 2, 110.0, 0.5, 0.03, 852398.2826599112, 0.9179732310657825,
     25429.619792173275, 1104.2535359385286),
    (1, 2, 110.0, 0.8, 0.03, 1181814.649573612, 0.9631577839247548,
     23920.71290166181, 1657.1571345689167),
    (2, 3, 230.0, 0.2, 0.0, 1896717.7223157017, 0.9344545956945454,
     14056.40663214564, 1111.4098042329963),
    (2, 3, 230.0, 0.5, 0.0, 4772200.340716228, 0.9575369907804114,
     15309.891320543467, 3442.9827935899625),
    (2, 3, 230.0, 0.65, 0.0, 6287002.442730186, 0.9527438055981285,
     15545.320036513773, 5413.734386659328),
    (3, 4, 320.0, 0.2, 0.0, 303604.0263022044, 0.8587860522549415,
     7852.118129114919, 120.03412025846812),
    (3, 4, 320.0, 0.5, 0.0, 730617.8159013254, 0.956006051786532,
     8788.39269658902, 307.0783460380258),
    (3, 4, 320.0, 0.8, 0.0, 1219911.885996888, 0.9865035641696666,
     9816.185787641556, 557.6382807353906)
]

@testset "Public binary bubble points" begin
    for row in BUBBLE_ROWS
        i, j, T, x1, k, P, y1, rhoL, rhoV = row
        x, m, sigma, epsilon, mass, kij = inputs(i, j, x1, k)
        bubble = bubble_point(T, x, m, sigma, epsilon, mass, kij)
        @test bubble.converged
        @test abs(bubble.P_Pa - P) <= 0.005 * P + 1000.0
        @test abs(bubble.y_vapor[1] - y1) <= 0.001
        @test abs(bubble.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
        @test abs(bubble.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
        @test isapprox(sum(bubble.y_vapor), 1.0; atol = 1e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3 > 0.0
        @test maximum(abs, bubble.log_fugacity_residual) < 1e-8
        liquid = evaluate_pressure(
            T, bubble.rho_liquid_mol_m3, x, m, sigma, epsilon, kij
        )
        vapor = evaluate_pressure(
            T, bubble.rho_vapor_mol_m3, bubble.y_vapor, m, sigma, epsilon, kij
        )
        @test isapprox(liquid.P_Pa, bubble.P_Pa; rtol = 1e-7)
        @test isapprox(vapor.P_Pa, bubble.P_Pa; rtol = 1e-7)
    end
end

@testset "Limits, derivatives, ordering, and validation" begin
    x, m, sigma, epsilon, mass, kij = inputs(1, 2, 0.37, 0.03)
    zero_density = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0

    dilute = evaluate_state(300.0, 1.0, x, m, sigma, epsilon, mass, kij, "vapor")
    @test abs(dilute.Z - 1.0) < 1e-6
    @test maximum(abs, dilute.lnphi) < 1e-6

    state = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")
    reversed = evaluate_state(
        298.15, 8e6, reverse(x), reverse(m), reverse(sigma),
        reverse(epsilon), reverse(mass), kij[end:-1:1, end:-1:1], "stable"
    )
    @test isapprox(state.rho_mol_m3, reversed.rho_mol_m3; rtol = 1e-10)
    @test isapprox(state.lnphi, reverse(reversed.lnphi); rtol = 1e-9, atol = 1e-11)

    rho = state.rho_mol_m3
    delta = 1e-5
    plus = evaluate_pressure(298.15, rho * (1 + delta), x, m, sigma, epsilon, kij)
    minus = evaluate_pressure(298.15, rho * (1 - delta), x, m, sigma, epsilon, kij)
    z_from_helmholtz = 1.0 +
        (plus.Ares_J_mol - minus.Ares_J_mol) / (2 * delta * R * 298.15)
    @test isapprox(state.Z, z_from_helmholtz; rtol = 1e-8, atol = 1e-9)

    dT = 298.15 * 1e-5
    hotter = evaluate_pressure(298.15 + dT, rho, x, m, sigma, epsilon, kij)
    colder = evaluate_pressure(298.15 - dT, rho, x, m, sigma, epsilon, kij)
    entropy_from_helmholtz = -(hotter.Ares_J_mol - colder.Ares_J_mol) / (2 * dT)
    @test isapprox(state.Sres_J_mol_K, entropy_from_helmholtz; rtol = 1e-7)

    @test_throws ArgumentError evaluate_pressure(
        0.0, rho, x, m, sigma, epsilon, kij
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, x, m, sigma, epsilon, kij
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, x, m, sigma, epsilon, mass, kij, "stable"
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, rho, [0.2, 0.2], m, sigma, epsilon, kij
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, rho, x, m[1:1], sigma, epsilon, kij
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, rho, x, m, sigma, epsilon, [0.0 0.03; 0.04 0.0]
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, x, m, sigma, epsilon, mass, kij, "unknown"
    )
end