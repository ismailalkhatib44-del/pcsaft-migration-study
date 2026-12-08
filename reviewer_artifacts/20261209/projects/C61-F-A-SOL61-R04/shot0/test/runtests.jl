using Test
using PCSAFT

const COMPONENTS = (
    (mw=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (mw=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    (mw=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    (mw=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
)

function inputs(indices, interaction=0.0)
    c = [COMPONENTS[i] for i in indices]
    n = length(c)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return ([v.m for v in c], [v.sigma for v in c],
            [v.epsilon for v in c], [v.mw for v in c], k)
end

# Frozen public values are validation data only. Production source does not
# import this file and contains no compound-specific parameters or case data.
const STATES = [
    (1, 0, 298.15, 1e6, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1e7, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1e6, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1e7, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1e6, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1e7, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1e6, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1e7, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public homogeneous states" begin
    for row in STATES
        i, j, T, P, x1, interaction, rho, Z, A, H, S = row
        indices = j == 0 ? [i] : [i, j]
        m, sigma, epsilon, mw, k = inputs(indices, interaction)
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        state = evaluate_state(T, P, x, m, sigma, epsilon, mw, k, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=3e-4, atol=0.02)
        @test isapprox(state.Z, Z; rtol=3e-4, atol=6e-5)
        @test isapprox(state.Ares_J_mol, A; rtol=3e-4, atol=0.03)
        @test isapprox(state.Hres_J_mol, H; rtol=3e-4, atol=0.05)
        @test isapprox(state.Sres_J_mol_K, S; rtol=1e-3, atol=0.001)
        fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, k)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=1e-7)
    end
end

const FUGACITY = [
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803)
]

@testset "Public fugacity coefficients" begin
    for (index, phi1, phi2) in FUGACITY
        i, j, T, P, x1, interaction = STATES[index][1:6]
        m, sigma, epsilon, mw, k = inputs([i, j], interaction)
        state = evaluate_state(T, P, [x1, 1.0 - x1],
                               m, sigma, epsilon, mw, k, "stable")
        @test state.converged
        @test isapprox(state.phi[1], phi1; rtol=0.001, atol=1e-5)
        @test isapprox(state.phi[2], phi2; rtol=0.001, atol=1e-5)
    end
end

const BUBBLES = [
    (1, 2, 110.0, 0.20, 0.03, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
    (1, 2, 110.0, 0.50, 0.03, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    (1, 2, 110.0, 0.80, 0.03, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    (2, 3, 230.0, 0.20, 0.00, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    (2, 3, 230.0, 0.50, 0.00, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    (2, 3, 230.0, 0.65, 0.00, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
    (3, 4, 320.0, 0.20, 0.00, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
    (3, 4, 320.0, 0.50, 0.00, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
    (3, 4, 320.0, 0.80, 0.00, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906)
]

@testset "Public binary bubble points" begin
    for (i, j, T, x1, interaction, P, y1, rhol, rhov) in BUBBLES
        m, sigma, epsilon, mw, k = inputs([i, j], interaction)
        x = [x1, 1.0 - x1]
        bubble = bubble_point(T, x, m, sigma, epsilon, mw, k)
        @test bubble.converged
        @test abs(bubble.P_Pa - P) <= 0.005 * P + 1000.0
        @test abs(bubble.y_vapor[1] - y1) <= 0.001
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-12)
        @test abs(bubble.rho_liquid_mol_m3 - rhol) <= 0.005 * rhol + 0.1
        @test abs(bubble.rho_vapor_mol_m3 - rhov) <= 0.005 * rhov + 0.1
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3 > 0.0
        @test maximum(bubble.fugacity_residual) < 1e-7
    end
end

@testset "Thermodynamic identities and parameter invariance" begin
    m, sigma, epsilon, mw, k = inputs([1, 2], 0.03)
    x = [0.3, 0.7]
    T = 280.0
    rho = 2000.0
    h = rho * 1e-4
    center = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    plus = evaluate_pressure(T, rho + h, x, m, sigma, epsilon, k)
    minus = evaluate_pressure(T, rho - h, x, m, sigma, epsilon, k)
    dA = (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * h)
    @test isapprox(center.Z, 1.0 + rho * dA / (R * T); rtol=1e-7)

    state = evaluate_state(T, center.P_Pa, x, m, sigma, epsilon, mw, k, "stable")
    dt = 0.01
    ap = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, k).Ares_J_mol
    am = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, k).Ares_J_mol
    @test isapprox(state.Sres_J_mol_K, -(ap - am) / (2.0 * dt); rtol=1e-6, atol=1e-6)
    @test isapprox(state.Gres_J_mol,
                   R * T * sum(x .* state.lnphi); rtol=1e-10, atol=1e-8)

    perm = [2, 1]
    swapped = evaluate_state(T, center.P_Pa, x[perm], m[perm], sigma[perm],
                             epsilon[perm], mw[perm], k[perm, perm], "stable")
    @test isapprox(state.rho_mol_m3, swapped.rho_mol_m3; rtol=1e-10)
    @test all(isapprox.(state.phi, swapped.phi[perm]; rtol=1e-10))

    zero = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0

    @test_throws DomainError evaluate_pressure(-1.0, rho, x, m, sigma, epsilon, k)
    @test_throws DomainError evaluate_pressure(T, -rho, x, m, sigma, epsilon, k)
    @test_throws DomainError evaluate_pressure(T, rho, [0.3, 0.3], m, sigma, epsilon, k)
    @test_throws DimensionMismatch evaluate_pressure(T, rho, x, [1.0], sigma, epsilon, k)
    @test_throws DomainError evaluate_pressure(T, rho, x, m, sigma, epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(T, 1e6, x, m, sigma, epsilon, mw, k, "unknown")
end