using Test
using PCSAFT

const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
)

function inputs(i, j, x1)
    ids = j == 0 ? [i] : [i, j]
    x = j == 0 ? [1.0] : [x1, 1.0 - x1]
    m = [COMPONENTS[k].m for k in ids]
    sigma = [COMPONENTS[k].sigma for k in ids]
    epsilon = [COMPONENTS[k].epsilon for k in ids]
    mass = [COMPONENTS[k].mass for k in ids]
    kij = zeros(length(ids), length(ids))
    if j != 0 && Set(ids) == Set([1, 2])
        kij[1, 2] = kij[2, 1] = 0.03
    end
    return x, m, sigma, epsilon, mass, kij
end

# i, j, T/K, P/Pa, x1, density, Z, Ares, Hres, Sres(T,rho)
const PUBLIC_STATES = [
    (1, 0, 298.15, 1e6, 1.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1e7, 1.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1e6, 1.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1e7, 1.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1e6, 1.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1e7, 1.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1e6, 1.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1e7, 1.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2e6, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2e6, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
]

@testset "Supplied homogeneous references" begin
    for row in PUBLIC_STATES
        i, j, T, P, x1, rho, z, ar, hr, sr = row
        args = inputs(i, j, x1)
        x, m, sigma, epsilon, mass, kij = args
        s = evaluate_state(T, P, args..., "stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, rho; rtol=5e-4, atol=0.02)
            @test isapprox(s.Z, z; rtol=2e-4, atol=6e-5)
            @test isapprox(s.Ares_J_mol, ar; rtol=5e-4, atol=0.005)
            @test isapprox(s.Hres_J_mol, hr; rtol=5e-4, atol=0.03)
            @test isapprox(s.Sres_J_mol_K, sr; rtol=0.004, atol=0.002)

            p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
            @test p.converged
            @test isapprox(p.P_Pa, P; rtol=1e-8)
            @test isapprox(s.Hres_J_mol - s.Ares_J_mol - T * s.Sres_J_mol_K,
                           R * T * (s.Z - 1.0); rtol=1e-10, atol=1e-8)
            @test isapprox(s.Gres_J_mol,
                           s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
                           rtol=1e-10, atol=1e-8)
            @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T);
                           rtol=1e-10, atol=1e-11)
        end
    end
end

const FUGACITY_ROWS = [
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803),
]

@testset "Supplied fugacity references" begin
    for (index, phi1, phi2) in FUGACITY_ROWS
        i, j, T, P, x1 = PUBLIC_STATES[index][1:5]
        s = evaluate_state(T, P, inputs(i, j, x1)..., "stable")
        @test s.converged
        @test abs(s.phi[1] - phi1) <= 0.001 * abs(phi1) + 1e-5
        @test abs(s.phi[2] - phi2) <= 0.001 * abs(phi2) + 1e-5
    end
end

# i, j, T, x1, P, y1, liquid density, vapor density
const BUBBLE_ROWS = [
    (1, 2, 110.0, 0.20, 472579.46698263625, 0.8243041722003566,
     26193.127074656597, 566.9511016425299),
    (1, 2, 110.0, 0.50, 852398.2826599112, 0.9179732310657825,
     25429.619792173275, 1104.2535359385286),
    (1, 2, 110.0, 0.80, 1181814.649573612, 0.9631577839247548,
     23920.71290166181, 1657.1571345689167),
    (2, 3, 230.0, 0.20, 1896717.7223157017, 0.9344545956945454,
     14056.40663214564, 1111.4098042329963),
    (2, 3, 230.0, 0.50, 4772200.340716228, 0.9575369907804114,
     15309.891320543467, 3442.9827935899625),
    (2, 3, 230.0, 0.65, 6287002.442730186, 0.9527438055981285,
     15545.320036513773, 5413.734386659328),
    (3, 4, 320.0, 0.20, 303604.0263022044, 0.8587860522549415,
     7852.118129114919, 120.03412025846812),
    (3, 4, 320.0, 0.50, 730617.8159013254, 0.956006051786532,
     8788.39269658902, 307.0783460380258),
    (3, 4, 320.0, 0.80, 1219911.885996888, 0.9865035641696666,
     9816.185787641556, 557.6382807353906),
]

@testset "Supplied bubble references" begin
    for (i, j, T, x1, P, y1, rhoL, rhoV) in BUBBLE_ROWS
        args = inputs(i, j, x1)
        x, m, sigma, epsilon, mass, kij = args
        b = bubble_point(T, args...)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test abs(b.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
            @test abs(b.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
            @test isapprox(sum(b.y_vapor), 1.0; atol=2e-15)
            @test all(t -> t >= 0.0, b.y_vapor)
            pl = evaluate_pressure(T, b.rho_liquid_mol_m3,
                                   x, m, sigma, epsilon, kij)
            pv = evaluate_pressure(T, b.rho_vapor_mol_m3,
                                   b.y_vapor, m, sigma, epsilon, kij)
            @test isapprox(pl.P_Pa, b.P_Pa; rtol=1e-7, atol=0.001)
            @test isapprox(pv.P_Pa, b.P_Pa; rtol=1e-7, atol=0.001)
            fugacity_error = log.(x) + b.lnphi_liquid -
                             log.(b.y_vapor) - b.lnphi_vapor
            @test maximum(abs.(fugacity_error)) < 2e-7
        end
    end
end

@testset "Limits, derivatives, ordering, and input validation" begin
    x, m, sigma, epsilon, mass, kij = inputs(2, 3, 0.37)
    T = 350.0
    zero_state = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test zero_state.converged
    @test zero_state.Z == 1.0
    @test zero_state.P_Pa == 0.0
    @test zero_state.Ares_J_mol == 0.0

    rho = 1200.0
    step = rho * 1e-5
    s0 = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    sp = evaluate_pressure(T, rho + step, x, m, sigma, epsilon, kij)
    sm = evaluate_pressure(T, rho - step, x, m, sigma, epsilon, kij)
    z_derivative = 1.0 + rho * (sp.Ares_J_mol - sm.Ares_J_mol) /
                            (2.0 * step * R * T)
    @test isapprox(s0.Z, z_derivative; atol=1e-7, rtol=1e-7)

    state = evaluate_state(T, 2e6, x, m, sigma, epsilon, mass, kij, "stable")
    permutation = [2, 1]
    reversed = evaluate_state(T, 2e6, x[permutation], m[permutation],
                              sigma[permutation], epsilon[permutation],
                              mass[permutation], kij[permutation, permutation],
                              "stable")
    @test state.converged && reversed.converged
    @test isapprox(state.rho_mol_m3, reversed.rho_mol_m3; rtol=1e-9)
    @test isapprox(state.lnphi[permutation], reversed.lnphi; rtol=1e-9, atol=1e-10)

    @test_throws ArgumentError evaluate_pressure(
        0.0, rho, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        T, -rho, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        T, rho, [0.4, 0.4], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        T, rho, [-0.1, 1.1], m, sigma, epsilon, kij)
    @test_throws DimensionMismatch evaluate_pressure(
        T, rho, x, [1.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        T, rho, x, m, sigma, epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(
        T, 0.0, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        T, 2e6, x, m, sigma, epsilon, mass, kij, "unknown")
end