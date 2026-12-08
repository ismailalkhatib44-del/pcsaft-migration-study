using Test
using PCSAFT

const PARAMETERS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(indices, interaction=0.0)
    rows = [PARAMETERS[i] for i in indices]
    n = length(rows)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return ([r.m for r in rows], [r.sigma for r in rows],
            [r.epsilon for r in rows], [r.mass for r in rows], k)
end

# T, P, component indices, x, kij, density, Z, Ares, Hres, Sres(T,rho).
const PUBLIC_STATES = [
    (298.15, 1.0e6, [1], [1.0], 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1.0e7, [1], [1.0], 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1.0e6, [2], [1.0], 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1.0e7, [2], [1.0], 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1.0e6, [3], [1.0], 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1.0e7, [3], [1.0], 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1.0e6, [4], [1.0], 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1.0e7, [4], [1.0], 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2.0e6, [1,2], [0.5,0.5], 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8.0e6, [1,2], [0.25,0.75], 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8.0e6, [1,2], [0.5,0.5], 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8.0e6, [1,2], [0.75,0.25], 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2.0e6, [2,3], [0.5,0.5], 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8.0e6, [2,3], [0.25,0.75], 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8.0e6, [2,3], [0.5,0.5], 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8.0e6, [2,3], [0.75,0.25], 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2.0e6, [3,4], [0.5,0.5], 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8.0e6, [3,4], [0.25,0.75], 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8.0e6, [3,4], [0.5,0.5], 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8.0e6, [3,4], [0.75,0.25], 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public homogeneous states and thermodynamic identities" begin
    for row in PUBLIC_STATES
        T, P, indices, x, interaction, rho, Z, A, H, S = row
        m, sigma, epsilon, mass, k = parameters(indices, interaction)
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, rho; rtol=5.0e-4, atol=0.03)
            @test isapprox(s.Z, Z; rtol=2.0e-4, atol=6.0e-5)
            @test isapprox(s.Ares_J_mol, A; rtol=0.003, atol=0.03)
            @test isapprox(s.Hres_J_mol, H; rtol=0.003, atol=0.2)
            @test isapprox(s.Sres_J_mol_K, S; rtol=0.006, atol=0.004)
            p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
            @test p.converged
            @test isapprox(p.P_Pa, P; rtol=2.0e-9, atol=1.0e-6)
            @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol=1.0e-11, atol=1.0e-8)
            @test isapprox(s.Z, P / (R * T * s.rho_mol_m3); rtol=2.0e-9)
            @test isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                           s.Ares_J_mol + R * T * (s.Z - 1.0);
                           rtol=1.0e-11, atol=1.0e-8)
            @test isapprox(s.Hres_J_mol - T * s.Sres_PT_J_mol_K,
                           s.Gres_J_mol; rtol=1.0e-11, atol=1.0e-8)
            @test isapprox(R * T * sum(x .* s.lnphi), s.Gres_J_mol;
                           rtol=1.0e-10, atol=1.0e-8)
        end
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

@testset "Public fugacity examples" begin
    for (index, phi1, phi2) in FUGACITY_REFERENCES
        T, P, indices, x, interaction = PUBLIC_STATES[index][1:5]
        m, sigma, epsilon, mass, k = parameters(indices, interaction)
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @test s.converged
        @test isapprox(s.phi[1], phi1; rtol=0.001, atol=1.0e-5)
        @test isapprox(s.phi[2], phi2; rtol=0.001, atol=1.0e-5)
    end
end

# T, components, x1, kij, P, y1, rhoL, rhoV.
const BUBBLE_REFERENCES = [
    (110.0, [1,2], 0.2, 0.03, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
    (110.0, [1,2], 0.5, 0.03, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    (110.0, [1,2], 0.8, 0.03, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    (230.0, [2,3], 0.2, 0.0, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    (230.0, [2,3], 0.5, 0.0, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    (230.0, [2,3], 0.65, 0.0, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
    (320.0, [3,4], 0.2, 0.0, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
    (320.0, [3,4], 0.5, 0.0, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
    (320.0, [3,4], 0.8, 0.0, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906)
]

@testset "Public binary bubble examples" begin
    for row in BUBBLE_REFERENCES
        T, indices, x1, interaction, P, y1, rhoL, rhoV = row
        m, sigma, epsilon, mass, k = parameters(indices, interaction)
        x = [x1, 1.0 - x1]
        b = bubble_point(T, x, m, sigma, epsilon, mass, k)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test isapprox(sum(b.y_vapor), 1.0; atol=2.0e-15)
            @test all(v -> 0.0 <= v <= 1.0, b.y_vapor)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
            @test abs(b.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
            @test abs(b.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
            @test maximum(abs.(b.fugacity_residual)) < 1.0e-7
            liquid = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
            vapor = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, k, "vapor")
            @test liquid.converged && vapor.converged
            if liquid.converged && vapor.converged
                residual = log.(x) .+ liquid.lnphi .-
                           log.(b.y_vapor) .- vapor.lnphi
                @test maximum(abs.(residual)) < 1.0e-7
            end
        end
    end
end

@testset "Derivative consistency, dilution, and validation" begin
    m, sigma, epsilon, mass, k = parameters([2,3])
    x = [0.37, 0.63]
    for rho in (0.0, 0.01, 1000.0, 7000.0)
        q = evaluate_pressure(350.0, rho, x, m, sigma, epsilon, k)
        input = PCSAFT._inputs(350.0, x, m, sigma, epsilon, k)
        d = PCSAFT._derivatives(input.T, rho, input.x, input.model)
        @test q.converged
        @test isapprox(q.Z, d.Z; rtol=1.0e-10, atol=1.0e-11)
        @test isapprox(q.Ares_J_mol, R * 350.0 * d.a;
                       rtol=1.0e-11, atol=1.0e-8)
    end
    ideal = evaluate_state(350.0, 0.001, x, m, sigma, epsilon, mass, k, "stable")
    @test ideal.converged
    @test abs(ideal.Z - 1.0) < 1.0e-6
    @test maximum(abs.(ideal.lnphi)) < 1.0e-6
    normalized = evaluate_state(350.0, 1.0e6, [37.0,63.0],
                                m, sigma, epsilon, mass, k, "stable")
    ordinary = evaluate_state(350.0, 1.0e6, x,
                              m, sigma, epsilon, mass, k, "stable")
    @test normalized.converged && ordinary.converged
    @test isapprox(normalized.rho_mol_m3, ordinary.rho_mol_m3; rtol=1.0e-12)

    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(350.0, -1.0, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(350.0, 100.0, [-0.1,1.1], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(350.0, 100.0, [0.0,0.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(350.0, 100.0, x, [1.0], sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(350.0, 100.0, x, m, sigma, epsilon, [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(350.0, 0.0, x, m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(350.0, 1.0e6, x, m, sigma, epsilon, mass, k, "unknown")
    @test_throws DomainError evaluate_pressure(350.0, 1.0e9, x, m, sigma, epsilon, k)

    m1, s1, e1, w1, k1 = parameters([2])
    no_equilibrium = bubble_point(1000.0, [0.5,0.5],
                                  [m1[1],m1[1]], [s1[1],s1[1]],
                                  [e1[1],e1[1]], [w1[1],w1[1]], zeros(2,2))
    @test !no_equilibrium.converged
end