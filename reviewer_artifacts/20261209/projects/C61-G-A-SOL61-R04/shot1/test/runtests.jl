using Test
using PCSAFT

const PARAMETERS = (
    N2=(m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    CH4=(m=1.0, sigma=3.7039, epsilon=150.030, mass=16.0425),
    propane=(m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    hexane=(m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(names, interaction=0.0)
    rows = [getproperty(PARAMETERS, name) for name in names]
    m = [row.m for row in rows]
    sigma = [row.sigma for row in rows]
    epsilon = [row.epsilon for row in rows]
    masses = [row.mass for row in rows]
    kij = zeros(length(rows), length(rows))
    if length(rows) == 2
        kij[1, 2] = kij[2, 1] = interaction
    end
    m, sigma, epsilon, masses, kij
end

# name(s), T[K], P[Pa], x1, kij, rho, Z, Ares, Hres, Sres(T,v)
const STATE_ROWS = [
    ((:N2,), 298.15, 1e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((:N2,), 298.15, 1e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((:CH4,), 298.15, 1e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((:CH4,), 298.15, 1e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((:propane,), 423.15, 1e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((:propane,), 423.15, 1e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((:hexane,), 548.15, 1e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((:hexane,), 548.15, 1e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((:N2, :CH4), 298.15, 2e6, 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((:N2, :CH4), 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((:N2, :CH4), 298.15, 8e6, 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((:N2, :CH4), 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((:CH4, :propane), 423.15, 2e6, 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((:CH4, :propane), 423.15, 8e6, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((:CH4, :propane), 423.15, 8e6, 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((:CH4, :propane), 423.15, 8e6, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((:propane, :hexane), 548.15, 2e6, 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((:propane, :hexane), 548.15, 8e6, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((:propane, :hexane), 548.15, 8e6, 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((:propane, :hexane), 548.15, 8e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public homogeneous states" begin
    for (names, T, P, x1, interaction, rho, Z, a, h, s) in STATE_ROWS
        m, sigma, epsilon, masses, kij = parameters(names, interaction)
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        result = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
        @test result.converged
        if result.converged
            @test isapprox(result.rho_mol_m3, rho; rtol=2e-4, atol=0.06)
            @test isapprox(result.Z, Z; rtol=2e-4, atol=6e-5)
            @test isapprox(result.Ares_J_mol, a; rtol=1e-3, atol=0.02)
            @test isapprox(result.Hres_J_mol, h; rtol=1e-3, atol=0.05)
            @test isapprox(result.Sres_J_mol_K, s; rtol=1e-3, atol=0.002)
            @test isapprox(result.Sres_TP_J_mol_K,
                           result.Sres_J_mol_K + PCSAFT.R * log(result.Z);
                           rtol=1e-11, atol=1e-10)
            @test isapprox(result.Gres_J_mol,
                           result.Hres_J_mol - T * result.Sres_TP_J_mol_K;
                           rtol=1e-11, atol=1e-8)
            @test isapprox(result.Gres_J_mol,
                           PCSAFT.R * T * sum(x .* result.lnphi);
                           rtol=1e-11, atol=1e-8)
            fixed = evaluate_pressure(T, result.rho_mol_m3,
                                      x, m, sigma, epsilon, kij)
            @test fixed.converged
            @test isapprox(fixed.P_Pa, P; rtol=2e-9, atol=1e-5)
            @test result.rho_mass_kg_m3 ≈
                  result.rho_mol_m3 * sum(x .* masses) / 1000.0

            # Entropy at the same T,v ideal-gas reference is the negative
            # temperature derivative of dimensional residual Helmholtz
            # energy at fixed density and composition.
            dt = T * 1e-5
            hotter = evaluate_pressure(T + dt, result.rho_mol_m3,
                                       x, m, sigma, epsilon, kij)
            colder = evaluate_pressure(T - dt, result.rho_mol_m3,
                                       x, m, sigma, epsilon, kij)
            entropy_derivative = -(hotter.Ares_J_mol - colder.Ares_J_mol) /
                                 (2.0 * dt)
            @test isapprox(result.Sres_J_mol_K, entropy_derivative;
                           rtol=1e-7, atol=1e-7)
        end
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

@testset "Public fugacity coefficients" begin
    for (index, phi1, phi2) in FUGACITY_ROWS
        names, T, P, x1, interaction = STATE_ROWS[index][1:5]
        m, sigma, epsilon, masses, kij = parameters(names, interaction)
        result = evaluate_state(T, P, [x1, 1.0 - x1],
                                m, sigma, epsilon, masses, kij, "stable")
        @test result.converged
        @test isapprox(result.phi[1], phi1; rtol=1e-3, atol=1e-5)
        @test isapprox(result.phi[2], phi2; rtol=1e-3, atol=1e-5)
    end
end

# names, T, x1, kij, bubble P, y1, liquid rho, vapor rho
const BUBBLE_ROWS = [
    ((:N2, :CH4), 110.0, 0.2, 0.03, 472579.46698263625,
     0.8243041722003566, 26193.127074656597, 566.9511016425299),
    ((:N2, :CH4), 110.0, 0.5, 0.03, 852398.2826599112,
     0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    ((:N2, :CH4), 110.0, 0.8, 0.03, 1181814.649573612,
     0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    ((:CH4, :propane), 230.0, 0.2, 0.0, 1896717.7223157017,
     0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    ((:CH4, :propane), 230.0, 0.5, 0.0, 4772200.340716228,
     0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    ((:CH4, :propane), 230.0, 0.65, 0.0, 6287002.442730186,
     0.9527438055981285, 15545.320036513773, 5413.734386659328),
    ((:propane, :hexane), 320.0, 0.2, 0.0, 303604.0263022044,
     0.8587860522549415, 7852.118129114919, 120.03412025846812),
    ((:propane, :hexane), 320.0, 0.5, 0.0, 730617.8159013254,
     0.956006051786532, 8788.39269658902, 307.0783460380258),
    ((:propane, :hexane), 320.0, 0.8, 0.0, 1219911.885996888,
     0.9865035641696666, 9816.185787641556, 557.6382807353906)
]

@testset "Public binary bubble points" begin
    for (names, T, x1, interaction, P, y1, rhoL, rhoV) in BUBBLE_ROWS
        m, sigma, epsilon, masses, kij = parameters(names, interaction)
        x = [x1, 1.0 - x1]
        result = bubble_point(T, x, m, sigma, epsilon, masses, kij)
        @test result.converged
        if result.converged
            @test isapprox(result.P_Pa, P; rtol=5e-3, atol=1000.0)
            @test abs(result.y_vapor[1] - y1) <= 0.001
            @test isapprox(result.rho_liquid_mol_m3, rhoL; rtol=5e-3, atol=0.1)
            @test isapprox(result.rho_vapor_mol_m3, rhoV; rtol=5e-3, atol=0.1)
            @test sum(result.y_vapor) ≈ 1.0
            @test all(v -> 0.0 <= v <= 1.0, result.y_vapor)
            @test result.rho_liquid_mol_m3 > result.rho_vapor_mol_m3 > 0.0
            @test maximum(abs.(result.fugacity_log_residual)) < 2e-8
            @test abs(result.pressure_residual_liquid) < 2e-8
            @test abs(result.pressure_residual_vapor) < 2e-8
            L = evaluate_pressure(T, result.rho_liquid_mol_m3,
                                  x, m, sigma, epsilon, kij)
            V = evaluate_pressure(T, result.rho_vapor_mol_m3,
                                  result.y_vapor, m, sigma, epsilon, kij)
            @test isapprox(L.P_Pa, result.P_Pa; rtol=2e-8)
            @test isapprox(V.P_Pa, result.P_Pa; rtol=2e-8)
        end
    end
end

@testset "Limits, derivatives, and validation" begin
    m, sigma, epsilon, masses, kij = parameters((:N2, :CH4), 0.03)
    x = [0.37, 0.63]
    zero_state = evaluate_pressure(310.0, 0.0, x, m, sigma, epsilon, kij)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    rho = 1700.0
    step = 0.02
    central = evaluate_pressure(310.0, rho, x, m, sigma, epsilon, kij)
    plus = evaluate_pressure(310.0, rho + step, x, m, sigma, epsilon, kij)
    minus = evaluate_pressure(310.0, rho - step, x, m, sigma, epsilon, kij)
    numerical_slope = (plus.P_Pa - minus.P_Pa) / (2.0 * step)
    @test isapprox(central.dP_drho, numerical_slope; rtol=1e-7)
    numerical_a_derivative =
        (plus.Ares_J_mol - minus.Ares_J_mol) /
        (2.0 * step * PCSAFT.R * 310.0)
    @test isapprox(central.Z, 1.0 + rho * numerical_a_derivative; rtol=1e-8)

    endpoint = evaluate_state(298.15, 1e6, [1.0, 0.0],
                              m, sigma, epsilon, masses, kij, "stable")
    pure_m, pure_s, pure_e, pure_M, pure_k = parameters((:N2,))
    pure = evaluate_state(298.15, 1e6, [1.0],
                          pure_m, pure_s, pure_e, pure_M, pure_k, "stable")
    @test endpoint.converged && pure.converged
    @test endpoint.rho_mol_m3 ≈ pure.rho_mol_m3
    @test endpoint.lnphi[1] ≈ pure.lnphi[1]
    @test isfinite(endpoint.lnphi[2])

    @test_throws ArgumentError evaluate_pressure(0.0, rho, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(310.0, -1.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(310.0, rho, [0.2, 0.2],
                                                 m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(310.0, rho, [-0.1, 1.1],
                                                 m, sigma, epsilon, kij)
    @test_throws DimensionMismatch evaluate_pressure(310.0, rho, x, [1.0],
                                                     sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(310.0, rho, x, m, sigma,
                                                 epsilon, [0.0 0.02; 0.03 0.0])
    @test_throws ArgumentError evaluate_state(310.0, 0.0, x, m, sigma,
                                               epsilon, masses, kij, "stable")
    @test_throws ArgumentError evaluate_state(310.0, 1e6, x, m, sigma,
                                               epsilon, masses, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(310.0, 1e8, x,
                                                 m, sigma, epsilon, kij)

    # A clearly supercritical pure endpoint has no distinct saturation split.
    no_split = bubble_point(1000.0, [1.0, 0.0],
                             m, sigma, epsilon, masses, kij)
    @test !no_split.converged
end