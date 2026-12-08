using Test
using GrossPCSAFT

const PARAMS = (
    (m = 1.2414, s = 3.2992, e = 89.223, mass = 28.0134),
    (m = 1.0000, s = 3.7039, e = 150.030, mass = 16.0425),
    (m = 2.0020, s = 3.6184, e = 208.110, mass = 44.0956),
    (m = 3.0576, s = 3.7983, e = 236.770, mass = 86.1754),
)

function parameters(indices)
    p = [PARAMS[i] for i in indices]
    return [q.m for q in p], [q.s for q in p],
           [q.e for q in p], [q.mass for q in p]
end

# Supplied rounded public observations; these values are confined to tests.
# Each row: T, P, first component, second component (0 for pure), x1, kij,
# density, Z, Ares, Hres, Sres at the same-density ideal-gas reference.
const PUBLIC_ROWS = [
    (298.15, 1e6, 1, 0, 1.00, .000, 404.64, .9969, -7.9182, -68.22, -.1768),
    (298.15, 1e7, 1, 0, 1.00, .000, 4062.73, .9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, 2, 0, 1.00, .000, 411.07, .9813, -46.8815, -163.74, -.2367),
    (298.15, 1e7, 2, 0, 1.00, .000, 4815.90, .8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, 3, 0, 1.00, .000, 301.06, .9441, -199.8159, -615.21, -.5170),
    (423.15, 1e7, 3, 0, 1.00, .000, 5864.61, .4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, 4, 0, 1.00, .000, 243.31, .9018, -462.6493, -1444.48, -.9745),
    (548.15, 1e7, 4, 0, 1.00, .000, 4475.52, .4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, 1, 2, .50, .030, 822.09, .9814, -47.8709, -216.35, -.4103),
    (298.15, 8e6, 1, 2, .25, .030, 3561.67, .9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, 1, 2, .50, .030, 3431.49, .9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, 1, 2, .75, .030, 3333.73, .9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, 2, 3, .50, .000, 596.37, .9532, -169.1060, -580.44, -.5830),
    (423.15, 8e6, 2, 3, .25, .000, 3259.66, .6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, 2, 3, .50, .000, 2751.76, .8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, 2, 3, .75, .000, 2483.84, .9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, 3, 4, .50, .000, 491.64, .8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, 3, 4, .25, .000, 3525.82, .4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, 3, 4, .50, .000, 2820.63, .6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, 3, 4, .75, .000, 2363.49, .7427, -1472.5881, -5068.77, -4.4211),
]

@testset "Public observations" begin
    for row in PUBLIC_ROWS
        T, P, i, j, x1, k, rho, Z, A, H, S = row
        indices = j == 0 ? [i] : [i, j]
        m, sigma, epsilon, mass = parameters(indices)
        x = j == 0 ? [1.0] : [x1, 1 - x1]
        K = j == 0 ? zeros(1, 1) : [0.0 k; k 0.0]
        q = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")
        @test q.converged
        if q.converged
            @test isapprox(q.rho_mol_m3, rho; rtol = 5e-4, atol = .08)
            @test isapprox(q.Z, Z; rtol = 5e-4, atol = 8e-5)
            @test isapprox(q.Ares_J_mol, A; rtol = 5e-4, atol = .03)
            @test isapprox(q.Hres_J_mol, H; rtol = 5e-4, atol = .15)
            @test isapprox(q.Sres_J_mol_K, S; rtol = 8e-4, atol = .006)
            @test isapprox(q.Gres_J_mol,
                           q.Hres_J_mol - T * q.Sres_TP_J_mol_K;
                           rtol = 1e-11, atol = 1e-8)
            @test isapprox(q.Gres_J_mol / (R * T), sum(x .* q.lnphi);
                           rtol = 1e-11, atol = 1e-11)
        end
    end
end

@testset "Thermodynamic derivative identities" begin
    m, sigma, epsilon, mass = parameters([2, 3])
    x, K = [0.4, 0.6], [0.0 0.017; 0.017 0.0]
    T, rho = 300.0, 800.0
    fixed = evaluate_pressure(T, rho, x, m, sigma, epsilon, K)
    @test fixed.converged
    q = evaluate_state(T, fixed.P_Pa, x, m, sigma, epsilon, mass, K, "vapor")
    @test q.converged
    @test isapprox(q.rho_mol_m3, rho; rtol = 1e-8)

    drho = 0.01
    plus = evaluate_pressure(T, rho + drho, x, m, sigma, epsilon, K)
    minus = evaluate_pressure(T, rho - drho, x, m, sigma, epsilon, K)
    Z_fd = 1 + rho * (plus.Ares_J_mol - minus.Ares_J_mol) / (2 * drho * R * T)
    @test isapprox(fixed.Z, Z_fd; rtol = 2e-8, atol = 2e-8)

    dt = 0.001
    ap = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, K).Ares_J_mol /
         (R * (T + dt))
    am = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, K).Ares_J_mol /
         (R * (T - dt))
    da_dT = (ap - am) / (2 * dt)
    H_fd = R * T * (-T * da_dT + fixed.Z - 1)
    @test isapprox(q.Hres_J_mol, H_fd; rtol = 2e-7, atol = 2e-5)

    # Independently perturb mole numbers at fixed volume, including the
    # density change and normalization of the new mole fractions.
    dn = 1e-5
    for k in 1:2
        np, nm = copy(x), copy(x)
        np[k] += dn
        nm[k] -= dn
        Np, Nm = sum(np), sum(nm)
        Ap = Np * evaluate_pressure(
            T, rho * Np, np / Np, m, sigma, epsilon, K
        ).Ares_J_mol / (R * T)
        Am = Nm * evaluate_pressure(
            T, rho * Nm, nm / Nm, m, sigma, epsilon, K
        ).Ares_J_mol / (R * T)
        mu_fd = (Ap - Am) / (2 * dn)
        @test isapprox(q.lnphi[k] + log(q.Z), mu_fd;
                       rtol = 5e-6, atol = 2e-7)
    end

    reverse_q = evaluate_state(
        T, fixed.P_Pa, reverse(x), reverse(m), reverse(sigma),
        reverse(epsilon), reverse(mass), K[[2, 1], [2, 1]], "vapor"
    )
    @test isapprox(q.rho_mol_m3, reverse_q.rho_mol_m3; rtol = 1e-10)
    @test isapprox(q.lnphi, reverse(reverse_q.lnphi); rtol = 1e-10, atol = 1e-11)

    zero_q = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, K)
    @test zero_q.P_Pa == 0
    @test zero_q.Z == 1
    @test zero_q.Ares_J_mol == 0
    dilute = evaluate_state(T, 1e-3, x, m, sigma, epsilon, mass, K, "vapor")
    @test dilute.converged
    @test abs(dilute.Z - 1) < 1e-7
    @test maximum(abs, dilute.lnphi) < 1e-7
end

@testset "Coexistence and density branches" begin
    m, sigma, epsilon, mass = parameters([2])
    K = zeros(1, 1)
    b = bubble_point(150.0, [1.0], m, sigma, epsilon, mass, K)
    @test b.converged
    if b.converged
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(150.0, b.P_Pa, [1.0], m, sigma, epsilon, mass, K, "liquid")
        v = evaluate_state(150.0, b.P_Pa, [1.0], m, sigma, epsilon, mass, K, "vapor")
        @test l.converged && v.converged
        @test isapprox(l.lnphi[1], v.lnphi[1]; atol = 2e-7)
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol = 1e-8)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol = 1e-8)
    end

    m, sigma, epsilon, mass = parameters([3, 4])
    K, x, T = zeros(2, 2), [0.4, 0.6], 320.0
    b = bubble_point(T, x, m, sigma, epsilon, mass, K)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol = 1e-14)
        @test all(z -> z > 0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, K, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, K, "vapor")
        @test l.converged && v.converged
        @test maximum(abs, log.(x) + l.lnphi -
                          log.(b.y_vapor) - v.lnphi) < 5e-7
    end
end

@testset "Input validation and endpoints" begin
    m, sigma, epsilon, mass = parameters([2, 3])
    K = zeros(2, 2)
    @test_throws ArgumentError evaluate_pressure(
        -1.0, 100.0, [0.5, 0.5], m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [0.5, 0.5], m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.2, 0.2], m, sigma, epsilon, K)
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 100.0, [1.0], m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], m, sigma, epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [0.5, 0.5], m, sigma, epsilon, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [0.5, 0.5], m, sigma, epsilon, mass, K, "unknown")

    endpoint = evaluate_state(
        300.0, 1e6, [1.0, 0.0], m, sigma, epsilon, mass, K, "vapor")
    pure = evaluate_state(
        300.0, 1e6, [1.0], m[1:1], sigma[1:1], epsilon[1:1],
        mass[1:1], zeros(1, 1), "vapor")
    @test endpoint.converged && pure.converged
    @test all(isfinite, endpoint.lnphi)
    @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol = 1e-10)
    @test isapprox(endpoint.lnphi[1], pure.lnphi[1]; atol = 1e-11)
end