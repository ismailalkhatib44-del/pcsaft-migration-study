using Test
using PCSAFT

const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(indices, interaction=0.0)
    components = [COMPONENTS[i] for i in indices]
    n = length(components)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return ([c.m for c in components],
            [c.sigma for c in components],
            [c.epsilon for c in components],
            [c.mass for c in components], k)
end

@testset "Input validation and dilute limit" begin
    m, s, e, M, k = parameters([2])
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5], m, s, e, k)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, s, e, M, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m, s, e, M, k, "other")
    vacuum = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, k)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0

    dilute = evaluate_state(300.0, 1.0, [1.0], m, s, e, M, k, "stable")
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-7)
    @test maximum(abs.(dilute.lnphi)) < 1.0e-7

    m, s, e, M, k = parameters([1, 2], 0.03)
    bad = [0.0 0.03; 0.04 0.0]
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5], m, s, e, bad)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.1, 1.1], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], m, s, e, k)
end

@testset "Thermodynamic derivatives and identities" begin
    m, s, e, M, k = parameters([1, 2], 0.03)
    T, rho, x = 298.15, 3000.0, [0.4, 0.6]
    fixed = evaluate_pressure(T, rho, x, m, s, e, k)
    dr = 0.01
    plus = evaluate_pressure(T, rho + dr, x, m, s, e, k)
    minus = evaluate_pressure(T, rho - dr, x, m, s, e, k)
    z_from_a = 1.0 + rho * (plus.Ares_J_mol - minus.Ares_J_mol) /
                          (2.0 * dr * R * T)
    @test isapprox(fixed.Z, z_from_a; rtol=2.0e-7, atol=2.0e-9)

    state = evaluate_state(T, fixed.P_Pa, x, m, s, e, M, k, "stable")
    @test state.converged
    @test isapprox(state.rho_mol_m3, rho; rtol=1.0e-8)

    dt = 0.002
    ap = evaluate_pressure(T + dt, rho, x, m, s, e, k).Ares_J_mol / (R * (T + dt))
    am = evaluate_pressure(T - dt, rho, x, m, s, e, k).Ares_J_mol / (R * (T - dt))
    aT = (ap - am) / (2.0 * dt)
    H = R * T * (-T * aT + fixed.Z - 1.0)
    @test isapprox(state.Hres_J_mol, H; rtol=2.0e-7, atol=1.0e-5)
    @test isapprox(state.Hres_J_mol - T * state.Sres_TP_J_mol_K,
                   state.Gres_J_mol; rtol=1.0e-11, atol=1.0e-8)
    @test isapprox(sum(x .* state.lnphi) * R * T,
                   state.Gres_J_mol; rtol=1.0e-11, atol=1.0e-8)
    @test isapprox(state.Sres_TP_J_mol_K - state.Sres_J_mol_K,
                   R * log(state.Z); atol=1.0e-10)

    dx = 1.0e-5
    xp, xm = [x[1] + dx, x[2] - dx], [x[1] - dx, x[2] + dx]
    axp = evaluate_pressure(T, rho, xp, m, s, e, k).Ares_J_mol / (R * T)
    axm = evaluate_pressure(T, rho, xm, m, s, e, k).Ares_J_mol / (R * T)
    @test isapprox((axp - axm) / (2.0 * dx),
                   state.lnphi[1] - state.lnphi[2]; rtol=2.0e-6, atol=1.0e-8)

    reverse_state = evaluate_state(T, fixed.P_Pa, reverse(x),
                                   reverse(m), reverse(s), reverse(e),
                                   reverse(M), k[end:-1:1, end:-1:1], "stable")
    @test reverse_state.converged
    @test isapprox(reverse_state.rho_mol_m3, state.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(reverse_state.lnphi, reverse(state.lnphi); rtol=1.0e-9)
end

# Supplied rounded public observations, used only in tests.
# (component indices, T, P, x1, kij, rho, Z, Ares, Hres, Sres(T,rho))
const PUBLIC_ROWS = [
    ([1], 298.15, 1.0e6, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ([1], 298.15, 1.0e7, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1.0e6, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ([2], 298.15, 1.0e7, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1.0e6, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ([3], 423.15, 1.0e7, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1.0e6, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ([4], 548.15, 1.0e7, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ([1,2], 298.15, 2.0e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ([1,2], 298.15, 8.0e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ([1,2], 298.15, 8.0e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ([1,2], 298.15, 8.0e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ([2,3], 423.15, 2.0e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ([2,3], 423.15, 8.0e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ([2,3], 423.15, 8.0e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ([2,3], 423.15, 8.0e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ([3,4], 548.15, 2.0e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ([3,4], 548.15, 8.0e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ([3,4], 548.15, 8.0e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ([3,4], 548.15, 8.0e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Twenty public reference states" begin
    for row in PUBLIC_ROWS
        ids, T, P, x1, interaction, rho, Z, A, H, S = row
        m, s, e, M, k = parameters(ids, interaction)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        value = evaluate_state(T, P, x, m, s, e, M, k, "stable")
        @test value.converged
        @test isapprox(value.rho_mol_m3, rho; rtol=5.0e-4, atol=0.015)
        @test isapprox(value.Z, Z; rtol=5.0e-4, atol=6.0e-5)
        @test isapprox(value.Ares_J_mol, A; rtol=5.0e-4, atol=0.01)
        @test isapprox(value.Hres_J_mol, H; rtol=5.0e-4, atol=0.03)
        @test isapprox(value.Sres_J_mol_K, S; rtol=7.0e-4, atol=1.5e-4)
        fixed = evaluate_pressure(T, value.rho_mol_m3, x, m, s, e, k)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=1.0e-8, atol=1.0e-4)
    end
end

@testset "Bubble equilibrium closure" begin
    # Identical components recover pure saturation with y=x.
    m = [1.0, 1.0]
    s = [3.7039, 3.7039]
    e = [150.03, 150.03]
    M = [16.0425, 16.0425]
    k = zeros(2, 2)
    x = [0.3, 0.7]
    b = bubble_point(150.0, x, m, s, e, M, k)
    @test b.converged
    if b.converged
        @test isapprox(b.y_vapor, x; atol=1.0e-7)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        L = evaluate_state(150.0, b.P_Pa, x, m, s, e, M, k, "liquid")
        V = evaluate_state(150.0, b.P_Pa, b.y_vapor, m, s, e, M, k, "vapor")
        @test L.converged && V.converged
        @test maximum(abs.(log.(x) + L.lnphi -
                           log.(b.y_vapor) - V.lnphi)) < 1.0e-6
    end

    m, s, e, M, k = parameters([3, 4])
    x = [0.5, 0.5]
    b = bubble_point(300.0, x, m, s, e, M, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-12)
        @test all(y -> 0.0 < y < 1.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        L = evaluate_state(300.0, b.P_Pa, x, m, s, e, M, k, "liquid")
        V = evaluate_state(300.0, b.P_Pa, b.y_vapor, m, s, e, M, k, "vapor")
        @test L.converged && V.converged
        @test maximum(abs.(log.(x) + L.lnphi -
                           log.(b.y_vapor) - V.lnphi)) < 1.0e-6
    end
end