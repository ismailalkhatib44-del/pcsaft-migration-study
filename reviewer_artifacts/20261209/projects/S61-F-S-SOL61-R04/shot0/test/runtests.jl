using Test
using PCSAFT

const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(indices, k=0.0)
    m = [COMPONENTS[i].m for i in indices]
    sigma = [COMPONENTS[i].sigma for i in indices]
    epsilon = [COMPONENTS[i].epsilon for i in indices]
    mass = [COMPONENTS[i].mass for i in indices]
    n = length(indices)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = k
        kij[2, 1] = k
    end
    m, sigma, epsilon, mass, kij
end

# Public references are validation data only; the source implementation
# contains neither these rows nor their identifiers.
# T, P, component indices, x1, kij, rho, Z, Ares, Hres, Sres(V,T).
const PUBLIC_ROWS = [
    (298.15, 1e6, (1,), 1.00, 0.000, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, (1,), 1.00, 0.000, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, (2,), 1.00, 0.000, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, (2,), 1.00, 0.000, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, (3,), 1.00, 0.000, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, (3,), 1.00, 0.000, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, (4,), 1.00, 0.000, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, (4,), 1.00, 0.000, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, (1, 2), 0.50, 0.030, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, (1, 2), 0.25, 0.030, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, (1, 2), 0.50, 0.030, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, (1, 2), 0.75, 0.030, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, (2, 3), 0.50, 0.000, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, (2, 3), 0.25, 0.000, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, (2, 3), 0.50, 0.000, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, (2, 3), 0.75, 0.000, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, (3, 4), 0.50, 0.000, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, (3, 4), 0.25, 0.000, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, (3, 4), 0.50, 0.000, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, (3, 4), 0.75, 0.000, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public thermodynamic states" begin
    for row in PUBLIC_ROWS
        T, P, indices, x1, k, rho, z, a, h, sref = row
        m, sigma, epsilon, mass, kij = parameters(indices, k)
        x = length(indices) == 1 ? [1.0] : [x1, 1.0 - x1]
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, rho; rtol=5e-4, atol=0.02)
            @test isapprox(s.Z, z; rtol=5e-4, atol=1e-4)
            @test isapprox(s.Ares_J_mol, a; rtol=2e-3, atol=0.03)
            @test isapprox(s.Hres_J_mol, h; rtol=2e-3, atol=0.15)
            @test isapprox(s.Sres_J_mol_K, sref; rtol=3e-3, atol=0.015)
            p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
            @test p.converged
            @test isapprox(p.P_Pa, P; rtol=1e-8)
            @test isapprox(P / (s.rho_mol_m3 * R * T), s.Z; rtol=1e-8)
            @test isapprox(s.Gres_J_mol, R * T * sum(x .* s.lnphi);
                           rtol=1e-10, atol=1e-8)
            @test isapprox(s.Ures_J_mol,
                           s.Ares_J_mol + T * s.Sres_J_mol_K;
                           rtol=1e-12, atol=1e-8)
            @test isapprox(s.Gres_J_mol,
                           s.Hres_J_mol - T * s.Sres_P_J_mol_K;
                           rtol=1e-12, atol=1e-8)
        end
    end
end

@testset "Dilute limit and derivatives" begin
    m, sigma, epsilon, mass, kij = parameters((2,))
    p0 = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, kij)
    @test p0.converged
    @test p0.P_Pa == 0.0
    @test p0.Z == 1.0
    @test p0.Ares_J_mol == 0.0

    low = evaluate_state(300.0, 1.0, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test low.converged
    if low.converged
        @test abs(low.Z - 1.0) < 1e-6
        @test abs(low.lnphi[1]) < 1e-6
    end

    T = 298.15
    s = evaluate_state(T, 1e7, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test s.converged
    if s.converged
        dt = 0.01
        ap = evaluate_pressure(T + dt, s.rho_mol_m3, [1.0],
                               m, sigma, epsilon, kij).Ares_J_mol / (R * (T + dt))
        am = evaluate_pressure(T - dt, s.rho_mol_m3, [1.0],
                               m, sigma, epsilon, kij).Ares_J_mol / (R * (T - dt))
        hfd = -R * T^2 * (ap - am) / (2dt) + R * T * (s.Z - 1.0)
        @test isapprox(s.Hres_J_mol, hfd; rtol=2e-7, atol=1e-5)
    end
end

@testset "Mixture symmetry and pure limit" begin
    m, sigma, epsilon, mass, kij = parameters((1, 2), 0.03)
    x = [0.23, 0.77]
    s = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")
    t = evaluate_state(298.15, 8e6, reverse(x), reverse(m), reverse(sigma),
                       reverse(epsilon), reverse(mass), kij[[2, 1], [2, 1]], "stable")
    @test s.converged && t.converged
    if s.converged && t.converged
        @test isapprox(s.rho_mol_m3, t.rho_mol_m3; rtol=1e-10)
        @test isapprox(s.Hres_J_mol, t.Hres_J_mol; rtol=1e-10)
        @test all(isapprox.(s.lnphi, reverse(t.lnphi); rtol=1e-9, atol=1e-10))
    end

    a = evaluate_state(298.15, 1e6, [0.0, 1.0], m, sigma, epsilon, mass, kij, "stable")
    mp, sp, ep, wp, kp = parameters((2,))
    b = evaluate_state(298.15, 1e6, [1.0], mp, sp, ep, wp, kp, "stable")
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-10)
        @test isapprox(a.Ares_J_mol, b.Ares_J_mol; rtol=1e-10)
        @test isapprox(a.lnphi[2], b.lnphi[1]; rtol=1e-9, atol=1e-10)
    end
end

@testset "Bubble equilibrium" begin
    m, sigma, epsilon, mass, kij = parameters((3, 4))
    T = 300.0
    x = [0.5, 0.5]
    b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test all(z -> z > 0.0, b.y_vapor)
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor,
                           m, sigma, epsilon, mass, kij, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            residual = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
            @test maximum(abs.(residual)) < 2e-7
            @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
            @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
        end
    end

    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        l = evaluate_state(T, endpoint.P_Pa, [1.0, 0.0],
                           m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(T, endpoint.P_Pa, [1.0, 0.0],
                           m, sigma, epsilon, mass, kij, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            @test abs(l.lnphi[1] - v.lnphi[1]) < 3e-7
        end
    end

    mp, sp, ep, wp, kp = parameters((2,))
    supercritical = bubble_point(300.0, [1.0], mp, sp, ep, wp, kp)
    @test !supercritical.converged
end

@testset "Validation" begin
    m, sigma, epsilon, mass, kij = parameters((1, 2), 0.03)
    @test_throws ArgumentError evaluate_state(
        0.0, 1e6, [0.5, 0.5], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [0.5, 0.5], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e6, [-0.1, 1.1], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e6, [0.4, 0.4], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e6, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e6, [0.5, 0.5], m, sigma, epsilon, mass,
        [0.0 0.03; 0.04 0.0], "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e6, [0.5, 0.5], m, sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [0.5, 0.5], m, sigma, epsilon, kij)
end