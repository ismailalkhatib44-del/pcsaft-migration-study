using Test
using TitanPCSAFT

const COMPONENTS = (
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770),
)

function parameters(ids, k=0.0)
    rows = [COMPONENTS[i] for i in ids]
    masses = [v[1] for v in rows]
    m = [v[2] for v in rows]
    sigma = [v[3] for v in rows]
    epsilon = [v[4] for v in rows]
    K = zeros(length(ids), length(ids))
    if length(ids) == 2
        K[1, 2] = K[2, 1] = k
    end
    return m, sigma, epsilon, masses, K
end

# The disclosed rounded public values are validation data only.
const PUBLIC_STATES = [
    (1, 0, 298.15, 1.0e6, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1.0e7, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1.0e6, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1.0e7, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1.0e6, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1.0e7, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1.0e6, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1.0e7, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2.0e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8.0e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8.0e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8.0e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2.0e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8.0e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8.0e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8.0e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2.0e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8.0e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8.0e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8.0e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
]

@testset "Disclosed density and caloric references" begin
    for row in PUBLIC_STATES
        i, j, T, P, x1, k, rho, Z, A, H, S = row
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        m, sigma, epsilon, masses, K = parameters(ids, k)
        state = evaluate_state(T, P, x, m, sigma, epsilon, masses, K, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=2.0e-4, atol=0.02)
        @test isapprox(state.Z, Z; atol=6.0e-5)
        @test isapprox(state.Ares_J_mol, A; rtol=5.0e-4, atol=0.1)
        @test isapprox(state.Hres_J_mol, H; rtol=5.0e-4, atol=0.5)
        @test isapprox(state.Sres_J_mol_K, S; rtol=1.0e-3, atol=0.01)
        pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, K)
        @test isapprox(pressure.P_Pa, P; rtol=2.0e-7, atol=1.0e-4)
        @test isapprox(state.Hres_J_mol - T * state.Sres_PT_J_mol_K,
                       state.Gres_J_mol; rtol=1.0e-10, atol=1.0e-8)
        @test isapprox(sum(x .* state.lnphi), state.Gres_J_mol / (R * T);
                       rtol=1.0e-10, atol=1.0e-11)
    end
end

const PHI_REFERENCES = [
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803),
]

@testset "Disclosed fugacity references" begin
    for (index, phi1, phi2) in PHI_REFERENCES
        i, j, T, P, x1, k = PUBLIC_STATES[index][1:6]
        m, sigma, epsilon, masses, K = parameters([i, j], k)
        s = evaluate_state(T, P, [x1, 1.0 - x1], m, sigma, epsilon,
                           masses, K, "stable")
        @test abs(s.phi[1] - phi1) <= 1.0e-3 * abs(phi1) + 1.0e-5
        @test abs(s.phi[2] - phi2) <= 1.0e-3 * abs(phi2) + 1.0e-5
    end
end

const BUBBLE_REFERENCES = [
    (1, 2, 110.0, 0.20, 0.03, 472579.46698263625, 0.8243041722003566,
     26193.127074656597, 566.9511016425299),
    (1, 2, 110.0, 0.50, 0.03, 852398.2826599112, 0.9179732310657825,
     25429.619792173275, 1104.2535359385286),
    (1, 2, 110.0, 0.80, 0.03, 1181814.649573612, 0.9631577839247548,
     23920.71290166181, 1657.1571345689167),
    (2, 3, 230.0, 0.20, 0.00, 1896717.7223157017, 0.9344545956945454,
     14056.40663214564, 1111.4098042329963),
    (2, 3, 230.0, 0.50, 0.00, 4772200.340716228, 0.9575369907804114,
     15309.891320543467, 3442.9827935899625),
    (2, 3, 230.0, 0.65, 0.00, 6287002.442730186, 0.9527438055981285,
     15545.320036513773, 5413.734386659328),
    (3, 4, 320.0, 0.20, 0.00, 303604.0263022044, 0.8587860522549415,
     7852.118129114919, 120.03412025846812),
    (3, 4, 320.0, 0.50, 0.00, 730617.8159013254, 0.956006051786532,
     8788.39269658902, 307.0783460380258),
    (3, 4, 320.0, 0.80, 0.00, 1219911.885996888, 0.9865035641696666,
     9816.185787641556, 557.6382807353906),
]

@testset "Disclosed binary bubble references" begin
    for row in BUBBLE_REFERENCES
        i, j, T, x1, k, P, y1, rhoL, rhoV = row
        m, sigma, epsilon, masses, K = parameters([i, j], k)
        x = [x1, 1.0 - x1]
        b = bubble_point(T, x, m, sigma, epsilon, masses, K)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
            @test abs(b.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
            @test abs(b.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
            L = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, masses, K, "liquid")
            V = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon,
                               masses, K, "vapor")
            @test maximum(abs.(log.(x) .+ L.lnphi .-
                                log.(b.y_vapor) .- V.lnphi)) < 1.0e-6
        end
    end
end

@testset "Thermodynamic derivatives, limits, and validation" begin
    m, sigma, epsilon, masses, K = parameters([1, 2], 0.03)
    x = [0.3, 0.7]
    T = 298.15
    s = evaluate_state(T, 5.0e6, x, m, sigma, epsilon, masses, K, "stable")
    rho = s.rho_mol_m3
    h = 1.0e-5
    aplus = evaluate_pressure(T, rho * (1.0 + h), x, m, sigma, epsilon, K).Ares_J_mol / (R * T)
    aminus = evaluate_pressure(T, rho * (1.0 - h), x, m, sigma, epsilon, K).Ares_J_mol / (R * T)
    @test isapprox((aplus - aminus) / (2.0 * h), s.Z - 1.0;
                   rtol=2.0e-6, atol=1.0e-8)
    # Differentiate extensive residual Helmholtz energy with respect to an
    # amount of component, holding volume and other amounts fixed.
    for k in 1:2
        np, nm = copy(x), copy(x)
        np[k] += h
        nm[k] -= h
        Np, Nm = sum(np), sum(nm)
        Ap = Np * evaluate_pressure(T, rho * Np, np ./ Np, m, sigma, epsilon, K).Ares_J_mol / (R * T)
        Am = Nm * evaluate_pressure(T, rho * Nm, nm ./ Nm, m, sigma, epsilon, K).Ares_J_mol / (R * T)
        @test isapprox((Ap - Am) / (2.0 * h), s.mu_res_over_RT[k];
                       rtol=2.0e-6, atol=1.0e-8)
    end
    reversed = evaluate_state(T, 5.0e6, reverse(x), reverse(m),
                              reverse(sigma), reverse(epsilon), reverse(masses),
                              K[[2, 1], [2, 1]], "stable")
    @test isapprox(reversed.rho_mol_m3, rho; rtol=1.0e-10)
    @test isapprox(reversed.lnphi, reverse(s.lnphi); rtol=1.0e-10, atol=1.0e-12)
    vacuum = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, K)
    @test vacuum.Z == 1.0
    @test vacuum.P_Pa == 0.0
    @test vacuum.Ares_J_mol == 0.0
    @test_throws ArgumentError evaluate_state(0.0, 1.0e5, x, m, sigma,
                                             epsilon, masses, K, "stable")
    @test_throws ArgumentError evaluate_state(T, -1.0, x, m, sigma,
                                             epsilon, masses, K, "stable")
    @test_throws ArgumentError evaluate_pressure(T, 100.0, [0.3, 0.3],
                                                 m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(T, 100.0, [-0.1, 1.1],
                                                 m, sigma, epsilon, K)
    @test_throws DimensionMismatch evaluate_pressure(T, 100.0, x,
                                                      [1.0], sigma, epsilon, K)
    badK = [0.0 0.03; 0.04 0.0]
    @test_throws ArgumentError evaluate_pressure(T, 100.0, x, m, sigma,
                                                 epsilon, badK)
end