using Test
using PCSAFT

const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
)

# Frozen public reference: component indices, T/K, P/Pa, x1, kij,
# molar density, Z, Ares, Hres, Sres. Reference rounding is accommodated.
const PUBLIC_ROWS = (
    (1, 0, 298.15, 1.0e6, 1.00, 0.000, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1.0e7, 1.00, 0.000, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1.0e6, 1.00, 0.000, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1.0e7, 1.00, 0.000, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1.0e6, 1.00, 0.000, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1.0e7, 1.00, 0.000, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1.0e6, 1.00, 0.000, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1.0e7, 1.00, 0.000, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2.0e6, 0.50, 0.030, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8.0e6, 0.25, 0.030, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8.0e6, 0.50, 0.030, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8.0e6, 0.75, 0.030, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2.0e6, 0.50, 0.000, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8.0e6, 0.25, 0.000, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8.0e6, 0.50, 0.000, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8.0e6, 0.75, 0.000, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2.0e6, 0.50, 0.000, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8.0e6, 0.25, 0.000, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8.0e6, 0.50, 0.000, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8.0e6, 0.75, 0.000, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
)

@testset "Frozen public states" begin
    for row in PUBLIC_ROWS
        i, j, T, P, x1, k, rho, Z, A, H, S = row
        ids = j == 0 ? [i] : [i, j]
        c = [COMPONENTS[q] for q in ids]
        m = [q.m for q in c]
        sigma = [q.sigma for q in c]
        epsilon = [q.epsilon for q in c]
        mass = [q.mass for q in c]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        kij = j == 0 ? zeros(1, 1) : [0.0 k; k 0.0]
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, rho; rtol=5.0e-4, atol=0.04)
            @test isapprox(s.Z, Z; rtol=5.0e-4, atol=6.0e-5)
            @test isapprox(s.Ares_J_mol, A; rtol=5.0e-4, atol=0.15)
            @test isapprox(s.Hres_J_mol, H; rtol=5.0e-4, atol=1.0)
            @test isapprox(s.Sres_J_mol_K, S; rtol=5.0e-4, atol=0.005)
            q = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
            @test q.converged
            @test isapprox(q.P_Pa, P; rtol=1.0e-8)
            @test isapprox(s.Gres_J_mol,
                           s.Hres_J_mol - T * s.Sres_PT_J_mol_K;
                           rtol=1.0e-11, atol=1.0e-8)
            @test isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                           s.Ares_J_mol + R_GAS * T * (s.Z - 1.0);
                           rtol=1.0e-11, atol=1.0e-8)
            @test isapprox(s.Sres_PT_J_mol_K,
                           s.Sres_J_mol_K + R_GAS * log(s.Z);
                           rtol=1.0e-11, atol=1.0e-11)
            @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R_GAS * T);
                           rtol=1.0e-11, atol=1.0e-11)
        end
    end
end

@testset "Derivative identities, limits, and component order" begin
    m = [1.0, 2.002]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    kij = [0.0 0.017; 0.017 0.0]
    x = [0.37, 0.63]
    T, rho = 350.0, 1500.0
    q = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    dr = rho * 1.0e-5
    qp = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, kij)
    qm = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, kij)
    dA = (qp.Ares_J_mol - qm.Ares_J_mol) / (2.0 * dr)
    @test isapprox(q.Z, 1.0 + rho * dA / (R_GAS * T); rtol=2.0e-8)

    s = evaluate_state(T, q.P_Pa, x, m, sigma, epsilon, mass, kij, "vapor")
    @test s.converged
    if s.converged
        dt = 0.002
        ap = evaluate_pressure(T + dt, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        am = evaluate_pressure(T - dt, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        da = (ap.Ares_J_mol / (R_GAS * (T + dt)) -
              am.Ares_J_mol / (R_GAS * (T - dt))) / (2.0 * dt)
        expected_H = R_GAS * T * (-T * da + s.Z - 1.0)
        @test isapprox(s.Hres_J_mol, expected_H; rtol=2.0e-7, atol=1.0e-5)
        expected_S = -(ap.Ares_J_mol - am.Ares_J_mol) / (2.0 * dt)
        @test isapprox(s.Sres_J_mol_K, expected_S;
                       rtol=2.0e-7, atol=1.0e-7)

        perm = [2, 1]
        r = evaluate_state(T, q.P_Pa, x[perm], m[perm], sigma[perm],
                           epsilon[perm], mass[perm], kij[perm, perm], "vapor")
        @test r.converged
        @test isapprox(r.rho_mol_m3, s.rho_mol_m3; rtol=1.0e-9)
        @test isapprox(r.lnphi[perm], s.lnphi; rtol=1.0e-9, atol=1.0e-10)
    end

    z = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0

    dilute = evaluate_state(T, 1.0, x, m, sigma, epsilon, mass, kij, "stable")
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-6)
    @test maximum(abs.(dilute.lnphi)) < 1.0e-6

    endpoint = evaluate_state(300.0, 1.0e6, [1.0, 0.0], m, sigma,
                              epsilon, mass, kij, "stable")
    pure = evaluate_state(300.0, 1.0e6, [1.0], m[1:1], sigma[1:1],
                          epsilon[1:1], mass[1:1], zeros(1, 1), "stable")
    @test endpoint.converged && pure.converged
    @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-9)
    @test isapprox(endpoint.lnphi[1], pure.lnphi[1]; atol=1.0e-10)
    @test all(isfinite, endpoint.lnphi)
end

@testset "Distinct density branches and bubble equilibria" begin
    m, sigma, epsilon, mass = [1.0], [3.7039], [150.03], [16.0425]
    kij = zeros(1, 1)
    vapor = evaluate_state(150.0, 1.0e6, [1.0], m, sigma, epsilon, mass, kij, "vapor")
    liquid = evaluate_state(150.0, 1.0e6, [1.0], m, sigma, epsilon, mass, kij, "liquid")
    @test vapor.converged && liquid.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    @test liquid.dP_drho_mol > 0.0 && vapor.dP_drho_mol > 0.0

    purebubble = bubble_point(150.0, [1.0], m, sigma, epsilon, mass, kij)
    @test purebubble.converged
    if purebubble.converged
        l = evaluate_state(150.0, purebubble.P_Pa, [1.0], m, sigma, epsilon,
                           mass, kij, "liquid")
        v = evaluate_state(150.0, purebubble.P_Pa, [1.0], m, sigma, epsilon,
                           mass, kij, "vapor")
        @test abs(l.lnphi[1] - v.lnphi[1]) < 1.0e-7
    end

    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    x = [0.5, 0.5]
    bubble = bubble_point(250.0, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test all(y -> y > 0.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(250.0, bubble.P_Pa, x, m, sigma, epsilon, mass,
                           kij, "liquid")
        v = evaluate_state(250.0, bubble.P_Pa, bubble.y_vapor, m, sigma,
                           epsilon, mass, kij, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) + l.lnphi -
                           log.(bubble.y_vapor) - v.lnphi)) < 1.0e-7
    end
end

@testset "Invalid inputs" begin
    m, sigma, epsilon, mass, kij = [1.0], [3.7], [150.0], [16.0], zeros(1, 1)
    @test_throws ArgumentError evaluate_state(0.0, 1.0e5, [1.0], m, sigma,
                                              epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0], m, sigma,
                                              epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.8], m,
                                                 sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -100.0, [1.0], m,
                                                 sigma, epsilon, kij)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 100.0, [1.0],
                                                      m, [3.7, 4.0], epsilon, kij)
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m,
                                              sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5, 0.5],
        [1.0, 2.0], [3.7, 3.8], [150.0, 200.0], [0.0 0.1; 0.2 0.0])
end