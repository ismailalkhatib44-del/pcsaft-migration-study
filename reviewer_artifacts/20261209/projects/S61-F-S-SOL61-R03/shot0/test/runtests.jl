using Test
using PCSAFT

const COMPONENTS = (
    (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
)

function parameters(indices, interaction=0.0)
    components = [COMPONENTS[i] for i in indices]
    n = length(indices)
    K = zeros(n, n)
    if n == 2
        K[1, 2] = interaction
        K[2, 1] = interaction
    end
    return (
        m=[c.m for c in components],
        sigma=[c.sigma for c in components],
        epsilon=[c.epsilon for c in components],
        mass=[c.mass for c in components],
        K=K
    )
end

# Supplied public rows are validation data only. No implementation function
# reads this file or dispatches on these rows.
const PUBLIC = [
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
    (3, 4, 548.15, 8.0e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Twenty supplied public states" begin
    for row in PUBLIC
        c1, c2, T, P, x1, interaction, rho_ref, Z_ref, A_ref, H_ref, S_ref = row
        ids = c2 == 0 ? [c1] : [c1, c2]
        x = c2 == 0 ? [1.0] : [x1, 1.0 - x1]
        p = parameters(ids, interaction)
        state = evaluate_state(T, P, x, p.m, p.sigma, p.epsilon,
                               p.mass, p.K, "stable")
        @test state.converged
        if state.converged
            # Public values are rounded and come from an independent implementation.
            @test isapprox(state.rho_mol_m3, rho_ref; rtol=3.0e-3)
            @test isapprox(state.Z, Z_ref; rtol=3.0e-3, atol=8.0e-5)
            @test isapprox(state.Ares_J_mol, A_ref; rtol=3.0e-3, atol=0.05)
            @test isapprox(state.Hres_J_mol, H_ref; rtol=3.0e-3, atol=0.15)
            @test isapprox(state.Sres_J_mol_K, S_ref; rtol=3.0e-3, atol=0.002)
            @test all(isfinite, state.lnphi)
            pressure = evaluate_pressure(T, state.rho_mol_m3, x,
                                         p.m, p.sigma, p.epsilon, p.K)
            @test pressure.converged
            @test isapprox(pressure.P_Pa, P; rtol=8.0e-9)
            @test isapprox(pressure.Z, state.Z; rtol=2.0e-13)
            @test isapprox(state.Gres_J_mol,
                           R * T * sum(x .* state.lnphi); atol=2.0e-9)
            @test isapprox(state.Hres_J_mol,
                           state.Ures_J_mol + R * T * (state.Z - 1.0);
                           atol=2.0e-9)
            @test isapprox(state.Sres_TP_J_mol_K,
                           state.Sres_J_mol_K + R * log(state.Z); atol=2.0e-12)
        end
    end
end

@testset "Limits and independent derivative checks" begin
    p = parameters([2, 3])
    x = [0.37, 0.63]
    T = 410.0
    rho = 2100.0
    xn, model = PCSAFT._parameters(x, p.m, p.sigma, p.epsilon, p.K)
    th = PCSAFT._thermo(T, rho, xn, model)
    @test isapprox(th.Z, 1.0 + rho * th.a_rho; atol=3.0e-12)

    h = 0.01
    ap = evaluate_pressure(T + h, rho, x, p.m, p.sigma, p.epsilon, p.K)
    am = evaluate_pressure(T - h, rho, x, p.m, p.sigma, p.epsilon, p.K)
    da_dT = (ap.Ares_J_mol / (R * (T + h)) -
             am.Ares_J_mol / (R * (T - h))) / (2.0 * h)
    @test isapprox(th.a_T, da_dT; rtol=3.0e-7, atol=1.0e-10)

    dilute = evaluate_pressure(T, 0.0, x, p.m, p.sigma, p.epsilon, p.K)
    @test dilute.converged
    @test dilute.P_Pa == 0.0
    @test dilute.Z == 1.0
    @test dilute.Ares_J_mol == 0.0

    a = evaluate_state(T, 3.0e6, x, p.m, p.sigma, p.epsilon,
                       p.mass, p.K, "stable")
    b = evaluate_state(T, 3.0e6, reverse(x), reverse(p.m), reverse(p.sigma),
                       reverse(p.epsilon), reverse(p.mass), p.K, "stable")
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=2.0e-10)
        @test all(isapprox.(a.lnphi, reverse(b.lnphi); atol=2.0e-10))
    end
end

function check_bubble(T, x, p)
    bubble = bubble_point(T, x, p.m, p.sigma, p.epsilon, p.mass, p.K)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=2.0e-15)
        @test all(z -> z >= 0.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(T, bubble.P_Pa, x, p.m, p.sigma,
                           p.epsilon, p.mass, p.K, "liquid")
        v = evaluate_state(T, bubble.P_Pa, bubble.y_vapor, p.m, p.sigma,
                           p.epsilon, p.mass, p.K, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            @test isapprox(l.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1.0e-7)
            @test isapprox(v.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1.0e-7)
            for i in eachindex(x)
                if x[i] > 0.0
                    residual = log(x[i]) + l.lnphi[i] -
                               log(bubble.y_vapor[i]) - v.lnphi[i]
                    @test abs(residual) < 1.0e-7
                end
            end
        end
    end
end

@testset "Pure endpoint and binary bubble equations" begin
    check_bubble(300.0, [1.0, 0.0], parameters([3, 4]))
    check_bubble(150.0, [0.4, 0.6], parameters([2, 3]))
end

@testset "Input validation" begin
    p = parameters([2])
    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e5, [1.0], p.m, p.sigma, p.epsilon, p.mass, p.K, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [1.0], p.m, p.sigma, p.epsilon, p.mass, p.K, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [0.0], p.m, p.sigma, p.epsilon, p.mass, p.K, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [-1.0], p.m, p.sigma, p.epsilon, p.mass, p.K, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [1.0], p.m, p.sigma, p.epsilon, p.mass, p.K, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], [-1.0], p.sigma, p.epsilon, p.K)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], p.m, p.sigma, p.epsilon, zeros(2, 2))

    q = parameters([2, 3])
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], q.m, q.sigma, q.epsilon,
        [0.0 0.1; 0.0 0.0])
    @test_throws DomainError evaluate_pressure(
        300.0, 1.0e9, [1.0], p.m, p.sigma, p.epsilon, p.K)

    a = evaluate_pressure(300.0, 100.0, [5.0, 5.0],
                          q.m, q.sigma, q.epsilon, q.K)
    b = evaluate_pressure(300.0, 100.0, [0.5, 0.5],
                          q.m, q.sigma, q.epsilon, q.K)
    @test a.P_Pa == b.P_Pa
end