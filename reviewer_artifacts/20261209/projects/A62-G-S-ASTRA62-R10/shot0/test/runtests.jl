using Test
using GrossPCSAFT

const GAS_R = 8.31446261815324

# Explicit fixture parameters supplied with the migration task.
const components = (
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0000, 3.7039, 150.030, 16.0425),
    (2.0020, 3.6184, 208.110, 44.0956),
    (3.0576, 3.7983, 236.770, 86.1754)
)

function parameters(ids, k)
    m = [components[i][1] for i in ids]
    s = [components[i][2] for i in ids]
    e = [components[i][3] for i in ids]
    mass = [components[i][4] for i in ids]
    K = zeros(length(ids), length(ids))
    if length(ids) == 2
        K[1, 2] = K[2, 1] = k
    end
    m, s, e, mass, K
end

# Each row contains component indices, T, P in bar, x1, kij,
# and the displayed density, Z, Ares, Hres and Sres.
const references = (
    ((1,), 298.15, 10, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 100, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 10, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 100, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 10, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 100, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 10, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 100, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1,2), 298.15, 20, 0.50, 0.030, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1,2), 298.15, 80, 0.25, 0.030, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1,2), 298.15, 80, 0.50, 0.030, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1,2), 298.15, 80, 0.75, 0.030, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2,3), 423.15, 20, 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2,3), 423.15, 80, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2,3), 423.15, 80, 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2,3), 423.15, 80, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3,4), 548.15, 20, 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3,4), 548.15, 80, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3,4), 548.15, 80, 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3,4), 548.15, 80, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
)

@testset "Supplied rounded reference states" begin
    for row in references
        ids, T, bar, x1, k, density, Z, A, H, S = row
        m, s, e, mass, K = parameters(ids, k)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        a = evaluate_state(T, bar * 1.0e5, x, m, s, e, mass, K, "stable")
        @test a.converged
        @test isapprox(a.rho_mol_m3, density; rtol=5.0e-4, atol=0.015)
        @test isapprox(a.Z, Z; rtol=5.0e-4, atol=0.0001)
        @test isapprox(a.Ares_J_mol, A; rtol=8.0e-4, atol=0.005)
        @test isapprox(a.Hres_J_mol, H; rtol=8.0e-4, atol=0.03)
        @test isapprox(a.Sres_J_mol_K, S; rtol=8.0e-4, atol=0.0003)

        b = evaluate_pressure(T, a.rho_mol_m3, x, m, s, e, K)
        @test isapprox(b.P_Pa, bar * 1.0e5; rtol=2.0e-10)
        @test isapprox(b.Ares_J_mol, a.Ares_J_mol; rtol=2.0e-12)
        @test isapprox(sum(x .* a.lnphi) * GAS_R * T, a.Gres_J_mol;
                       rtol=1.0e-10, atol=1.0e-8)
        @test isapprox(a.Hres_J_mol - T * a.Sres_TP_J_mol_K,
                       a.Gres_J_mol; rtol=1.0e-10, atol=1.0e-8)
    end
end

@testset "Derivative identities and component order" begin
    m, s, e, mass, K = parameters((1, 2), 0.030)
    T, rho = 250.0, 3500.0
    x = [0.37, 0.63]
    p = evaluate_pressure(T, rho, x, m, s, e, K)
    dr = rho * 1.0e-5
    plus = evaluate_pressure(T, rho + dr, x, m, s, e, K)
    minus = evaluate_pressure(T, rho - dr, x, m, s, e, K)
    derivative = (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * dr)
    @test isapprox(p.Z, 1.0 + rho * derivative / (GAS_R * T);
                   rtol=2.0e-8)
    @test isapprox(p.dP_drho, (plus.P_Pa - minus.P_Pa) / (2.0 * dr);
                   rtol=2.0e-8)

    a = evaluate_state(T, p.P_Pa, x, m, s, e, mass, K, "stable")
    b = evaluate_state(T, p.P_Pa, reverse(x), reverse(m), reverse(s),
                       reverse(e), reverse(mass), K, "stable")
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-11)
    @test isapprox(a.lnphi, reverse(b.lnphi); rtol=1.0e-10)

    dt = 0.002
    ap = evaluate_pressure(T + dt, rho, x, m, s, e, K).Ares_J_mol
    am = evaluate_pressure(T - dt, rho, x, m, s, e, K).Ares_J_mol
    @test isapprox(a.Sres_J_mol_K, -(ap - am) / (2.0 * dt);
                   rtol=1.0e-7)

    dx = 1.0e-6
    xp = [x[1] + dx, x[2] - dx]
    xm = [x[1] - dx, x[2] + dx]
    axp = evaluate_pressure(T, rho, xp, m, s, e, K).Ares_J_mol
    axm = evaluate_pressure(T, rho, xm, m, s, e, K).Ares_J_mol
    @test isapprox(a.lnphi[1] - a.lnphi[2],
                   (axp - axm) / (2.0 * dx * GAS_R * T);
                   rtol=1.0e-7, atol=1.0e-9)
end

@testset "Phase selection and binary coexistence" begin
    m, s, e, mass, K = parameters((3,), 0.0)
    a = evaluate_state(300.0, 1.0e6, [1.0], m, s, e, mass, K, "vapor")
    b = evaluate_state(300.0, 1.0e6, [1.0], m, s, e, mass, K, "liquid")
    stable = evaluate_state(300.0, 1.0e6, [1.0], m, s, e, mass, K, "stable")
    @test b.rho_mol_m3 > a.rho_mol_m3
    @test isapprox(stable.Gres_J_mol, min(a.Gres_J_mol, b.Gres_J_mol);
                   atol=1.0e-7)

    m, s, e, mass, K = parameters((3, 4), 0.0)
    x = [0.4, 0.6]
    bubble = bubble_point(300.0, x, m, s, e, mass, K)
    @test bubble.converged
    @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
    @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
    @test bubble.y_vapor[1] > x[1]
    L = evaluate_state(300.0, bubble.P_Pa, x, m, s, e, mass, K, "liquid")
    V = evaluate_state(300.0, bubble.P_Pa, bubble.y_vapor,
                       m, s, e, mass, K, "vapor")
    @test isapprox(L.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1.0e-7)
    @test isapprox(V.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1.0e-7)
    @test maximum(abs, log.(x) .+ L.lnphi .-
                  log.(bubble.y_vapor) .- V.lnphi) < 1.0e-7
end

@testset "Input validation" begin
    m, s, e, mass, K = parameters((1, 2), 0.030)
    @test_throws ArgumentError evaluate_pressure(0.0, 10.0, [0.5, 0.5], m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [0.5, 0.5], m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.2, 0.7], m, s, e, K)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 10.0, [1.0], m, s, e, K)
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [0.5, 0.5],
                                               m, s, e, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [0.5, 0.5],
                                               m, s, e, mass, K, "unknown")
    asymmetric = [0.0 0.1; 0.0 0.0]
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5, 0.5],
                                                  m, s, e, asymmetric)
end