using Test
using PCSAFT

const PARAMS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

function parameters(indices, interaction=0.0)
    p = PARAMS[indices]
    n = length(p)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    (m=[q.m for q in p], sigma=[q.sigma for q in p],
     epsilon=[q.epsilon for q in p], mass=[q.mass for q in p], kij=k)
end

# Supplied public values are validation fixtures only. The EOS does not
# load these values or identify a calculation by its inputs or identifier.
# Columns: component indices, T, P, x1, kij, rho, mass rho, Z, A, H, Sv.
const PUBLIC = [
    ([1], 298.15, 1e6, 1.00, 0.000, 404.64, 11.34, 0.9969, -7.9182, -68.22, -0.1768),
    ([1], 298.15, 1e7, 1.00, 0.000, 4062.73, 113.81, 0.9929, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1e6, 1.00, 0.000, 411.07, 6.59, 0.9813, -46.8815, -163.74, -0.2367),
    ([2], 298.15, 1e7, 1.00, 0.000, 4815.90, 77.26, 0.8376, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1e6, 1.00, 0.000, 301.06, 13.28, 0.9441, -199.8159, -615.21, -0.5170),
    ([3], 423.15, 1e7, 1.00, 0.000, 5864.61, 258.60, 0.4847, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1e6, 1.00, 0.000, 243.31, 20.97, 0.9018, -462.6493, -1444.48, -0.9745),
    ([4], 548.15, 1e7, 1.00, 0.000, 4475.52, 385.68, 0.4903, -5208.2323, -17111.90, -17.4778),
    ([1,2], 298.15, 2e6, 0.50, 0.030, 822.09, 18.11, 0.9814, -47.8709, -216.35, -0.4103),
    ([1,2], 298.15, 8e6, 0.25, 0.030, 3561.67, 67.80, 0.9061, -269.2326, -1067.81, -1.8976),
    ([1,2], 298.15, 8e6, 0.50, 0.030, 3431.49, 75.59, 0.9405, -177.2957, -837.18, -1.7182),
    ([1,2], 298.15, 8e6, 0.75, 0.030, 3333.73, 83.41, 0.9680, -103.8937, -651.16, -1.5698),
    ([2,3], 423.15, 2e6, 0.50, 0.000, 596.37, 17.93, 0.9532, -169.1060, -580.44, -0.5830),
    ([2,3], 423.15, 8e6, 0.25, 0.000, 3259.66, 120.88, 0.6976, -1287.0971, -4100.81, -4.1349),
    ([2,3], 423.15, 8e6, 0.50, 0.000, 2751.76, 82.74, 0.8263, -706.2933, -2441.60, -2.6569),
    ([2,3], 423.15, 8e6, 0.75, 0.000, 2483.84, 57.27, 0.9155, -339.8320, -1374.14, -1.7414),
    ([3,4], 548.15, 2e6, 0.50, 0.000, 491.64, 32.02, 0.8926, -512.7661, -1676.75, -1.2304),
    ([3,4], 548.15, 8e6, 0.25, 0.000, 3525.82, 266.75, 0.4978, -3623.4371, -11748.81, -10.6481),
    ([3,4], 548.15, 8e6, 0.50, 0.000, 2820.63, 183.72, 0.6223, -2363.0848, -7785.79, -6.7525),
    ([3,4], 548.15, 8e6, 0.75, 0.000, 2363.49, 129.08, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public rounded reference states" begin
    for row in PUBLIC
        indices, T, P, x1, k, rho, massrho, Z, A, H, S = row
        p = parameters(indices, k)
        x = length(indices) == 1 ? [1.0] : [x1, 1.0 - x1]
        st = evaluate_state(T, P, x, p.m, p.sigma, p.epsilon,
                            p.mass, p.kij, "stable")
        @test st.converged
        if st.converged
            @test isapprox(st.rho_mol_m3, rho; rtol=3e-4, atol=0.02)
            @test isapprox(st.rho_mass_kg_m3, massrho; rtol=3e-4, atol=0.02)
            @test isapprox(st.Z, Z; rtol=1e-4, atol=6e-5)
            @test isapprox(st.Ares_J_mol, A; rtol=1e-3, atol=0.1)
            @test isapprox(st.Hres_J_mol, H; rtol=2e-3, atol=0.3)
            @test isapprox(st.Sres_J_mol_K, S; rtol=2e-3, atol=0.003)
            pr = evaluate_pressure(T, st.rho_mol_m3, x,
                                   p.m, p.sigma, p.epsilon, p.kij)
            @test pr.converged
            @test isapprox(pr.P_Pa, P; rtol=1e-9, atol=1e-4)
            @test isapprox(st.Gres_J_mol,
                           st.Hres_J_mol - T * st.Sres_TP_J_mol_K;
                           rtol=1e-12, atol=1e-8)
            @test isapprox(sum(x .* st.lnphi), st.Gres_J_mol / (R * T);
                           rtol=1e-10, atol=1e-10)
            @test isapprox(st.Hres_J_mol - T * st.Sres_J_mol_K,
                           st.Ares_J_mol + R * T * (st.Z - 1.0);
                           rtol=1e-12, atol=1e-8)
        end
    end
end

@testset "Thermodynamic derivatives at fixed density" begin
    p = parameters([2, 3], 0.025)
    T = 320.0
    rho = 6000.0
    x = [0.35, 0.65]
    q = evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, p.kij)
    @test q.converged
    dr = rho * 1e-4
    ap = evaluate_pressure(T, rho + dr, x,
                           p.m, p.sigma, p.epsilon, p.kij).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x,
                           p.m, p.sigma, p.epsilon, p.kij).Ares_J_mol
    @test isapprox(q.Z, 1.0 + rho * (ap - am) / (2.0 * dr * R * T);
                   atol=2e-7, rtol=2e-6)

    # Use a positive-pressure homogeneous state for the caloric identity.
    st = evaluate_state(423.15, 8e6, x, p.m, p.sigma, p.epsilon,
                        p.mass, p.kij, "stable")
    @test st.converged
    if st.converged
        T = 423.15
        dt = 0.01
        rp = evaluate_pressure(T + dt, st.rho_mol_m3, x,
                               p.m, p.sigma, p.epsilon, p.kij)
        rm = evaluate_pressure(T - dt, st.rho_mol_m3, x,
                               p.m, p.sigma, p.epsilon, p.kij)
        at = (rp.Ares_J_mol / (R * (T + dt)) -
              rm.Ares_J_mol / (R * (T - dt))) / (2.0 * dt)
        h = R * T * (-T * at + st.Z - 1.0)
        @test isapprox(st.Hres_J_mol, h; rtol=1e-6, atol=1e-4)
    end
end

@testset "Limits, permutation, and input validation" begin
    p = parameters([1, 2], 0.03)
    q0 = evaluate_pressure(300.0, 0.0, [0.4, 0.6],
                           p.m, p.sigma, p.epsilon, p.kij)
    @test q0.converged
    @test q0.P_Pa == 0.0
    @test q0.Z == 1.0
    @test q0.Ares_J_mol == 0.0
    q = evaluate_pressure(300.0, 1e-6, [0.4, 0.6],
                          p.m, p.sigma, p.epsilon, p.kij)
    @test abs(q.Z - 1.0) < 1e-7

    a = evaluate_state(298.15, 8e6, [0.25, 0.75],
                       p.m, p.sigma, p.epsilon, p.mass, p.kij, "stable")
    b = evaluate_state(298.15, 8e6, [0.75, 0.25],
                       reverse(p.m), reverse(p.sigma), reverse(p.epsilon),
                       reverse(p.mass), p.kij[[2, 1], [2, 1]], "stable")
    @test a.converged && b.converged
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-10)
    @test isapprox(a.Ares_J_mol, b.Ares_J_mol; rtol=1e-10)
    @test isapprox(a.lnphi, reverse(b.lnphi); rtol=1e-9, atol=1e-10)

    pure = parameters([2])
    e = evaluate_state(300.0, 1e6, [0.0, 1.0],
                       p.m, p.sigma, p.epsilon, p.mass, p.kij, "stable")
    f = evaluate_state(300.0, 1e6, [1.0],
                       pure.m, pure.sigma, pure.epsilon,
                       pure.mass, pure.kij, "stable")
    @test e.converged && f.converged
    @test isapprox(e.rho_mol_m3, f.rho_mol_m3; rtol=1e-10)
    @test isapprox(e.lnphi[2], f.lnphi[1]; rtol=1e-9, atol=1e-10)

    @test_throws ArgumentError evaluate_pressure(
        0.0, 100.0, [0.4, 0.6], p.m, p.sigma, p.epsilon, p.kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [0.4, 0.6], p.m, p.sigma, p.epsilon, p.kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.4, 0.5], p.m, p.sigma, p.epsilon, p.kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [-0.1, 1.1], p.m, p.sigma, p.epsilon, p.kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.4, 0.6], p.m, p.sigma, p.epsilon, zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.4, 0.6], p.m, p.sigma, p.epsilon,
        [0.0 0.03; 0.02 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [0.4, 0.6], p.m, p.sigma, p.epsilon,
        p.mass, p.kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e6, [0.4, 0.6], p.m, p.sigma, p.epsilon,
        p.mass, p.kij, "unknown")
end

@testset "Binary bubble equilibrium and phase branches" begin
    # Identical components must reduce exactly to pure saturation while
    # retaining a nontrivial normalized binary vapor composition.
    m = [1.0, 1.0]
    sigma = [3.7039, 3.7039]
    epsilon = [150.03, 150.03]
    mass = [16.0425, 16.0425]
    kij = zeros(2, 2)
    x = [0.3, 0.7]
    bubble = bubble_point(150.0, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test isapprox(bubble.y_vapor, x; atol=1e-7)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(150.0, bubble.P_Pa, x, m, sigma, epsilon,
                           mass, kij, "liquid")
        v = evaluate_state(150.0, bubble.P_Pa, bubble.y_vapor,
                           m, sigma, epsilon, mass, kij, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(bubble.y_vapor) .- v.lnphi)) < 2e-7
    end

    p = parameters([3, 4])
    x = [0.4, 0.6]
    bubble = bubble_point(350.0, x, p.m, p.sigma, p.epsilon, p.mass, p.kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test all(y -> 0.0 < y < 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(350.0, bubble.P_Pa, x, p.m, p.sigma,
                           p.epsilon, p.mass, p.kij, "liquid")
        v = evaluate_state(350.0, bubble.P_Pa, bubble.y_vapor, p.m, p.sigma,
                           p.epsilon, p.mass, p.kij, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(bubble.y_vapor) .- v.lnphi)) < 2e-7
    end

    above_critical = bubble_point(2000.0, [0.3, 0.7],
                                 m, sigma, epsilon, mass, kij)
    @test !above_critical.converged
end