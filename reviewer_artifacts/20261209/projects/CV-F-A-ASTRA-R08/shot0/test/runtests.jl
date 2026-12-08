using Test
using PCSAFT

const COMPONENTS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

function parameters(ids, interaction=0.0)
    components = COMPONENTS[ids]
    m = [c.m for c in components]
    s = [c.sigma for c in components]
    e = [c.epsilon for c in components]
    w = [c.mass for c in components]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return m, s, e, w, k
end

# Supplied public values are used only in tests, never by the implementation.
const PUBLIC_STATES = [
    ([1], 298.15, 1e6, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ([1], 298.15, 1e7, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1e6, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ([2], 298.15, 1e7, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1e6, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ([3], 423.15, 1e7, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1e6, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ([4], 548.15, 1e7, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ([1,2], 298.15, 2e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ([1,2], 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ([1,2], 298.15, 8e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ([1,2], 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ([2,3], 423.15, 2e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ([2,3], 423.15, 8e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ([2,3], 423.15, 8e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ([2,3], 423.15, 8e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ([3,4], 548.15, 2e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ([3,4], 548.15, 8e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ([3,4], 548.15, 8e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ([3,4], 548.15, 8e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public density, Z, and caloric values" begin
    for row in PUBLIC_STATES
        ids, T, P, x1, interaction, rho, Z, A, H, S = row
        m, s, e, w, k = parameters(ids, interaction)
        x = length(ids) == 1 ? [1.0] : [x1, 1 - x1]
        state = evaluate_state(T, P, x, m, s, e, w, k, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=2e-4, atol=0.06)
        @test isapprox(state.Z, Z; rtol=2e-4, atol=8e-5)
        @test isapprox(state.Ares_J_mol, A; rtol=3e-4, atol=0.03)
        @test isapprox(state.Hres_J_mol, H; rtol=1e-3, atol=0.1)
        @test isapprox(state.Sres_J_mol_K, S; rtol=1e-3, atol=0.002)
        fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, s, e, k)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=2e-7, atol=1e-6)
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

@testset "Public fugacity coefficients" begin
    for (index, phi1, phi2) in PUBLIC_PHI
        ids, T, P, x1, interaction = PUBLIC_STATES[index][1:5]
        m, s, e, w, k = parameters(ids, interaction)
        state = evaluate_state(T, P, [x1, 1 - x1], m, s, e, w, k, "stable")
        @test state.converged
        @test isapprox(state.phi[1], phi1; rtol=0.001, atol=1e-5)
        @test isapprox(state.phi[2], phi2; rtol=0.001, atol=1e-5)
    end
end

const PUBLIC_BUBBLES = [
    ([1,2], 110.0, 0.2, 0.03, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
    ([1,2], 110.0, 0.5, 0.03, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    ([1,2], 110.0, 0.8, 0.03, 1181814.649573612, 0.9631577839237548, 23920.71290166181, 1657.1571345689167),
    ([2,3], 230.0, 0.2, 0.00, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    ([2,3], 230.0, 0.5, 0.00, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    ([2,3], 230.0, 0.65, 0.00, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
    ([3,4], 320.0, 0.2, 0.00, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
    ([3,4], 320.0, 0.5, 0.00, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
    ([3,4], 320.0, 0.8, 0.00, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906)
]

@testset "Public binary bubble points" begin
    for row in PUBLIC_BUBBLES
        ids, T, x1, interaction, P, y1, rhoL, rhoV = row
        m, s, e, w, k = parameters(ids, interaction)
        x = [x1, 1 - x1]
        result = bubble_point(T, x, m, s, e, w, k)
        @test result.converged
        if result.converged
            @test isapprox(result.P_Pa, P; rtol=0.005, atol=1000)
            @test abs(result.y_vapor[1] - y1) <= 0.001
            @test isapprox(sum(result.y_vapor), 1.0; atol=1e-13)
            @test isapprox(result.rho_liquid_mol_m3, rhoL; rtol=0.005, atol=0.1)
            @test isapprox(result.rho_vapor_mol_m3, rhoV; rtol=0.005, atol=0.1)
            @test result.rho_liquid_mol_m3 > result.rho_vapor_mol_m3 > 0

            liquid = evaluate_state(T, result.P_Pa, x, m, s, e, w, k, "liquid")
            vapor = evaluate_state(T, result.P_Pa, result.y_vapor, m, s, e, w, k, "vapor")
            @test liquid.converged && vapor.converged
            @test maximum(abs.(log.(x) + liquid.lnphi -
                               log.(result.y_vapor) - vapor.lnphi)) < 1e-5
        end
    end
end

@testset "Thermodynamic identities and input checks" begin
    m, s, e, w, k = parameters([2, 3])
    x = [0.4, 0.6]
    T, rho = 350.0, 2500.0
    fixed = evaluate_pressure(T, rho, x, m, s, e, k)
    dr = rho * 1e-4
    plus = evaluate_pressure(T, rho + dr, x, m, s, e, k)
    minus = evaluate_pressure(T, rho - dr, x, m, s, e, k)
    da_drho = (plus.Ares_J_mol - minus.Ares_J_mol) / (2 * dr * PCSAFT.R * T)
    @test isapprox(fixed.Z, 1 + rho * da_drho; rtol=1e-6, atol=1e-7)

    state = evaluate_state(423.15, 2e6, x, m, s, e, w, k, "stable")
    @test state.converged
    @test isapprox(state.Gres_J_mol,
                   PCSAFT.R * 423.15 * sum(x .* state.lnphi); rtol=1e-11)
    @test isapprox(state.Hres_J_mol - 423.15 * state.Sres_TP_J_mol_K,
                   state.Gres_J_mol; rtol=1e-11)
    @test isapprox(state.Sres_TP_J_mol_K - state.Sres_J_mol_K,
                   PCSAFT.R * log(state.Z); atol=1e-12)

    ideal = evaluate_pressure(300.0, 0.0, x, m, s, e, k)
    @test ideal.converged
    @test ideal.P_Pa == 0
    @test ideal.Z == 1
    @test ideal.Ares_J_mol == 0

    reversed = evaluate_state(423.15, 2e6, reverse(x), reverse(m), reverse(s),
                              reverse(e), reverse(w), k[2:-1:1, 2:-1:1], "stable")
    @test isapprox(reversed.rho_mol_m3, state.rho_mol_m3; rtol=1e-11)
    @test isapprox(reversed.lnphi, reverse(state.lnphi); rtol=1e-10, atol=1e-12)

    @test_throws ArgumentError evaluate_pressure(-1.0, rho, x, m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(T, -1.0, x, m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.2, 0.2], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [-0.1, 1.1], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, s, e, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, s, e, w, k, "stable")
    @test_throws ArgumentError evaluate_state(T, 1e6, x, m, s, e, w, k, "unknown")
end