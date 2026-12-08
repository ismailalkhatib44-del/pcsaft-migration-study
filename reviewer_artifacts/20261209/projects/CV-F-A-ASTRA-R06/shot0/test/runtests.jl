using Test
using PCSAFT

const MM = [1.2414, 1.0, 2.0020, 3.0576]
const SS = [3.2992, 3.7039, 3.6184, 3.7983]
const EE = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

function interaction(indices)
    k = zeros(length(indices), length(indices))
    if indices == [1, 2]
        k[1, 2] = k[2, 1] = 0.03
    end
    k
end

# Supplied public references are used only in tests.
# T, pressure in bar, first mole fraction, component indices,
# density, total Z, Ares, Hres, Sres(T,rho).
const PUBLIC = [
    (298.15, 10.0, 1.0, [1], 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 100.0, 1.0, [1], 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 10.0, 1.0, [2], 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 100.0, 1.0, [2], 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 10.0, 1.0, [3], 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 100.0, 1.0, [3], 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 10.0, 1.0, [4], 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 100.0, 1.0, [4], 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 20.0, 0.50, [1, 2], 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 80.0, 0.25, [1, 2], 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 80.0, 0.50, [1, 2], 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 80.0, 0.75, [1, 2], 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 20.0, 0.50, [2, 3], 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 80.0, 0.25, [2, 3], 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 80.0, 0.50, [2, 3], 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 80.0, 0.75, [2, 3], 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 20.0, 0.50, [3, 4], 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 80.0, 0.25, [3, 4], 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 80.0, 0.50, [3, 4], 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 80.0, 0.75, [3, 4], 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public density, Z, and caloric references" begin
    for row in PUBLIC
        T, pb, x1, ids, rho, z, a, h, s = row
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        k = interaction(ids)
        state = evaluate_state(T, pb * 1.0e5, x, MM[ids], SS[ids],
                               EE[ids], MW[ids], k, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=1.0e-3, atol=0.02)
        @test isapprox(state.Z, z; rtol=1.0e-3, atol=6.0e-5)
        @test isapprox(state.Ares_J_mol, a; rtol=1.0e-3, atol=0.05)
        @test isapprox(state.Hres_J_mol, h; rtol=1.0e-3, atol=0.1)
        @test isapprox(state.Sres_J_mol_K, s; rtol=2.0e-3, atol=8.0e-4)
        fixed = evaluate_pressure(T, state.rho_mol_m3, x, MM[ids],
                                  SS[ids], EE[ids], k)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, pb * 1.0e5; rtol=2.0e-8)
        @test isapprox(sum(x .* state.lnphi) * R * T,
                       state.Gres_J_mol; atol=1.0e-8, rtol=1.0e-10)
        @test isapprox(state.Hres_J_mol - T * state.Sres_TP_J_mol_K,
                       state.Gres_J_mol; atol=1.0e-8, rtol=1.0e-10)
    end
end

const PHI_REFERENCE = [
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803)
]

@testset "Public fugacity references" begin
    for (j, phi1, phi2) in PHI_REFERENCE
        T, pb, x1, ids = PUBLIC[j][1:4]
        state = evaluate_state(T, pb * 1.0e5, [x1, 1.0 - x1],
                               MM[ids], SS[ids], EE[ids], MW[ids],
                               interaction(ids), "stable")
        @test state.converged
        @test isapprox(exp(state.lnphi[1]), phi1; rtol=0.001, atol=1.0e-5)
        @test isapprox(exp(state.lnphi[2]), phi2; rtol=0.001, atol=1.0e-5)
    end
end

# T, component indices, liquid x1, P, vapor y1, liquid density, vapor density.
const BUBBLES = [
    (110.0, [1, 2], 0.20, 472579.46698263625, 0.8243041722003566,
     26193.127074656597, 566.9511016425299),
    (110.0, [1, 2], 0.50, 852398.2826599112, 0.9179732310657825,
     25429.619792173275, 1104.2535359385286),
    (110.0, [1, 2], 0.80, 1181814.649573612, 0.9631577839247548,
     23920.71290166181, 1657.1571345689167),
    (230.0, [2, 3], 0.20, 1896717.7223157017, 0.9344545956945454,
     14056.40663214564, 1111.4098042329963),
    (230.0, [2, 3], 0.50, 4772200.340716228, 0.9575369907804114,
     15309.891320543467, 3442.9827935899625),
    (230.0, [2, 3], 0.65, 6287002.442730186, 0.9527438055981285,
     15545.320036513773, 5413.734386659328),
    (320.0, [3, 4], 0.20, 303604.0263022044, 0.8587860522549415,
     7852.118129114919, 120.03412025846812),
    (320.0, [3, 4], 0.50, 730617.8159013254, 0.956006051786532,
     8788.39269658902, 307.0783460380258),
    (320.0, [3, 4], 0.80, 1219911.885996888, 0.9865035641696666,
     9816.185787641556, 557.6382807353906)
]

@testset "Public bubble references and equilibrium residuals" begin
    for (T, ids, x1, pref, yref, rlref, rvref) in BUBBLES
        x = [x1, 1.0 - x1]
        k = interaction(ids)
        b = bubble_point(T, x, MM[ids], SS[ids], EE[ids], MW[ids], k)
        @test b.converged
        if b.converged
            @test isapprox(b.P_Pa, pref; rtol=0.005, atol=1000.0)
            @test abs(b.y_vapor[1] - yref) <= 0.001
            @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
            @test isapprox(b.rho_liquid_mol_m3, rlref; rtol=0.005, atol=0.1)
            @test isapprox(b.rho_vapor_mol_m3, rvref; rtol=0.005, atol=0.1)
            liquid = evaluate_state(T, b.P_Pa, x, MM[ids], SS[ids],
                                    EE[ids], MW[ids], k, "liquid")
            vapor = evaluate_state(T, b.P_Pa, b.y_vapor, MM[ids], SS[ids],
                                   EE[ids], MW[ids], k, "vapor")
            @test liquid.converged && vapor.converged
            mismatch = log.(x) + liquid.lnphi -
                       log.(b.y_vapor) - vapor.lnphi
            @test maximum(abs, mismatch) < 2.0e-7
        end
    end
end

@testset "Thermodynamic derivatives, symmetry, limits, and validation" begin
    T = 340.0
    rho = 2400.0
    x = [0.37, 0.63]
    m = [1.4, 2.7]
    sigma = [3.5, 3.9]
    epsilon = [140.0, 225.0]
    k = [0.0 0.017; 0.017 0.0]
    a(t, r, xx) = evaluate_pressure(t, r, xx, m, sigma, epsilon, k).Ares_J_mol / (R * t)
    fixed = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    dr = rho * 1.0e-4
    finite_difference_Z = 1.0 + rho *
        (a(T, rho + dr, x) - a(T, rho - dr, x)) / (2.0 * dr)
    @test isapprox(fixed.Z, finite_difference_Z; rtol=2.0e-7, atol=2.0e-8)

    t, xx, p = PCSAFT._inputs(T, x, m, sigma, epsilon, k)
    deriv = PCSAFT._thermo(t, rho, xx, p)
    @test isapprox(deriv.Z, 1.0 + rho * deriv.da_drho; atol=1.0e-11)
    dt = 0.01
    dT_fd = (a(T + dt, rho, x) - a(T - dt, rho, x)) / (2.0 * dt)
    @test isapprox(deriv.da_dT, dT_fd; rtol=2.0e-7, atol=1.0e-10)
    dx = 1.0e-5
    ax_fd = (a(T, rho, x + [dx, -dx]) -
             a(T, rho, x - [dx, -dx])) / (2.0 * dx)
    @test isapprox(deriv.mu[1] - deriv.mu[2], ax_fd; rtol=2.0e-7, atol=1.0e-8)

    swapped = evaluate_pressure(T, rho, reverse(x), reverse(m),
                                reverse(sigma), reverse(epsilon), k)
    @test isapprox(swapped.P_Pa, fixed.P_Pa; rtol=1.0e-13)
    @test isapprox(swapped.Ares_J_mol, fixed.Ares_J_mol; rtol=1.0e-13)

    vacuum = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0

    pure = evaluate_pressure(T, rho, [1.0], [m[1]], [sigma[1]],
                             [epsilon[1]], zeros(1, 1))
    endpoint = evaluate_pressure(T, rho, [1.0, 0.0], m, sigma, epsilon, k)
    @test isapprox(endpoint.P_Pa, pure.P_Pa; rtol=1.0e-13)

    @test_throws ArgumentError evaluate_pressure(-1.0, rho, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, -rho, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.2, 0.2], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [-0.1, 1.1], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, sigma, epsilon, zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, sigma, epsilon,
                                                 [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, sigma, epsilon,
                                              [30.0, 70.0], k, "stable")
    @test_throws ArgumentError evaluate_state(T, 1.0e5, x, m, sigma, epsilon,
                                              [30.0, 70.0], k, "unknown")
end