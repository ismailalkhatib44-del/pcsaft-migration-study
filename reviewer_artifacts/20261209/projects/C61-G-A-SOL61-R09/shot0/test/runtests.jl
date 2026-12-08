using Test
using PCSAFT

const PARAMS = (
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0, 3.7039, 150.03, 16.0425),
    (2.0020, 3.6184, 208.11, 44.0956),
    (3.0576, 3.7983, 236.77, 86.1754),
)

function inputs(ids, interaction=0.0)
    m = [PARAMS[i][1] for i in ids]
    s = [PARAMS[i][2] for i in ids]
    e = [PARAMS[i][3] for i in ids]
    mass = [PARAMS[i][4] for i in ids]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return m, s, e, mass, k
end

# T/K, P/Pa, component indices, x1, kij, rho, Z, Ares, Hres, Sres(T,rho).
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

@testset "Public homogeneous states and thermodynamic identities" begin
    for row in PUBLIC_STATES
        T, P, ids, x1, interaction, rho, Z, A, H, S = row
        m, sigma, epsilon, mass, k = inputs(ids, interaction)
        x = length(ids) == 1 ? [1.0] : [x1, 1-x1]
        result = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @test result.converged
        @test isapprox(result.rho_mol_m3, rho; rtol=0.001, atol=0.05)
        @test isapprox(result.Z, Z; rtol=0.001, atol=0.0001)
        @test isapprox(result.Ares_J_mol, A; rtol=0.003, atol=0.05)
        @test isapprox(result.Hres_J_mol, H; rtol=0.003, atol=0.1)
        @test isapprox(result.Sres_J_mol_K, S; rtol=0.005, atol=0.01)
        @test abs(result.pressure_residual) < 1e-8
        @test isapprox(result.Z, P/(result.rho_mol_m3*R_GAS*T); rtol=1e-8)
        @test isapprox(
            result.Hres_J_mol - T*result.Sres_PT_J_mol_K,
            result.Gres_PT_J_mol; rtol=1e-11, atol=1e-8
        )
        @test isapprox(
            sum(x .* result.lnphi), result.Gres_PT_J_mol/(R_GAS*T);
            rtol=1e-10, atol=1e-11
        )
        direct = evaluate_pressure(T, result.rho_mol_m3, x, m, sigma, epsilon, k)
        @test direct.converged
        @test isapprox(direct.P_Pa, P; rtol=1e-8)
        @test isapprox(direct.Ares_J_mol, result.Ares_J_mol; rtol=1e-11)
    end
end

const FUGACITY = (
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803),
)

@testset "Public fugacity values" begin
    for (index, phi1, phi2) in FUGACITY
        T, P, ids, x1, interaction = PUBLIC_STATES[index][1:5]
        m, sigma, epsilon, mass, k = inputs(ids, interaction)
        result = evaluate_state(
            T, P, [x1, 1-x1], m, sigma, epsilon, mass, k, "stable"
        )
        @test isapprox(result.phi[1], phi1; rtol=0.001, atol=1e-5)
        @test isapprox(result.phi[2], phi2; rtol=0.001, atol=1e-5)
    end
end

const BUBBLES = (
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

@testset "Public bubble points" begin
    for (T, ids, x1, interaction, P, y1, rhoL, rhoV) in BUBBLES
        m, sigma, epsilon, mass, k = inputs(ids, interaction)
        x = [x1, 1-x1]
        result = bubble_point(T, x, m, sigma, epsilon, mass, k)
        @test result.converged
        if result.converged
            @test isapprox(result.P_Pa, P; rtol=0.005, atol=1000)
            @test abs(result.y_vapor[1] - y1) <= 0.001
            @test abs(sum(result.y_vapor) - 1) < 1e-14
            @test minimum(result.y_vapor) > 0
            @test result.rho_liquid_mol_m3 > result.rho_vapor_mol_m3 > 0
            @test isapprox(result.rho_liquid_mol_m3, rhoL; rtol=0.005, atol=0.1)
            @test isapprox(result.rho_vapor_mol_m3, rhoV; rtol=0.005, atol=0.1)
            liquid = evaluate_state(
                T, result.P_Pa, x, m, sigma, epsilon, mass, k, "liquid"
            )
            vapor = evaluate_state(
                T, result.P_Pa, result.y_vapor,
                m, sigma, epsilon, mass, k, "vapor"
            )
            @test maximum(abs.(
                log.(x) .+ liquid.lnphi .-
                log.(result.y_vapor) .- vapor.lnphi
            )) < 1e-6
        end
    end
end

@testset "Derivative consistency and component order" begin
    m, sigma, epsilon, mass, k = inputs((1,2), 0.03)
    x = [0.3, 0.7]
    T, rho = 298.15, 3000.0
    p = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    drho = rho * 1e-4
    plus = evaluate_pressure(T, rho+drho, x, m, sigma, epsilon, k)
    minus = evaluate_pressure(T, rho-drho, x, m, sigma, epsilon, k)
    da = (plus.Ares_J_mol-minus.Ares_J_mol)/(2*drho*R_GAS*T)
    @test isapprox(p.Z, 1+rho*da; rtol=3e-6)
    dp = (plus.P_Pa-minus.P_Pa)/(2*drho)
    @test isapprox(p.dP_drho_Pa_m3_mol, dp; rtol=3e-6)
    state = evaluate_state(T, p.P_Pa, x, m, sigma, epsilon, mass, k, "stable")
    dt = T * 1e-4
    ap = evaluate_pressure(T+dt, rho, x, m, sigma, epsilon, k).Ares_J_mol /
         (R_GAS*(T+dt))
    am = evaluate_pressure(T-dt, rho, x, m, sigma, epsilon, k).Ares_J_mol /
         (R_GAS*(T-dt))
    aT = (ap-am)/(2*dt)
    @test isapprox(
        state.Hres_J_mol, R_GAS*T*(-T*aT+p.Z-1); rtol=3e-6
    )
    reversed = evaluate_state(
        T, p.P_Pa, reverse(x), reverse(m), reverse(sigma),
        reverse(epsilon), reverse(mass), k[[2,1],[2,1]], "stable"
    )
    @test isapprox(state.rho_mol_m3, reversed.rho_mol_m3; rtol=1e-10)
    @test isapprox(state.lnphi, reverse(reversed.lnphi); rtol=1e-9, atol=1e-10)
    bubble = bubble_point(
        110.0, [0.5,0.5], reverse(m), reverse(sigma), reverse(epsilon),
        reverse(mass), k[[2,1],[2,1]]
    )
    @test bubble.converged
    if bubble.converged
        @test isapprox(bubble.P_Pa, BUBBLES[2][5]; rtol=0.005, atol=1000)
        @test abs(bubble.y_vapor[2]-BUBBLES[2][6]) <= 0.001
    end
end

@testset "Limits and invalid inputs" begin
    m, sigma, epsilon, mass, k = inputs((2,))
    ideal = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, k)
    @test ideal.P_Pa == 0
    @test ideal.Z == 1
    @test ideal.Ares_J_mol == 0
    @test ideal.converged
    @test_throws ArgumentError evaluate_pressure(
        0.0, 1.0, [1.0], m, sigma, epsilon, k
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], m, sigma, epsilon, k
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5], m, sigma, epsilon, k
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], m, sigma, epsilon, mass, k, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], m, sigma, epsilon, mass, k, "unknown"
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [1.0], [1.0,2.0], sigma, epsilon, k
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [1.0], m, sigma, epsilon, ones(1,1)
    )
    m2, s2, e2, mass2, k2 = inputs((1,2), 0.03)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5,0.5], m2, s2, e2, [0.0 0.03; 0.04 0.0]
    )
    failed = bubble_point(1000.0, [1.0], m, sigma, epsilon, mass, k)
    @test !failed.converged
end