using Test
using TitanPCSAFT

# Public rows are validation data only. The implementation has no component
# names, public identifiers, or property tables.
const PARAMETERS = [
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770)
]

function inputs(ids, interaction=0.0)
    masses = [PARAMETERS[i][1] for i in ids]
    m = [PARAMETERS[i][2] for i in ids]
    sigma = [PARAMETERS[i][3] for i in ids]
    epsilon = [PARAMETERS[i][4] for i in ids]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return m, sigma, epsilon, masses, k
end

# ids, T/K, P/Pa, first mole fraction, kij, rho, Ares, Hres, Sres
const PUBLIC_ROWS = [
    ([1], 298.15, 1e6, 1.0, 0.0, 404.64, -7.9182, -68.22, -0.1768),
    ([1], 298.15, 1e7, 1.0, 0.0, 4062.73, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1e6, 1.0, 0.0, 411.07, -46.8815, -163.74, -0.2367),
    ([2], 298.15, 1e7, 1.0, 0.0, 4815.90, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1e6, 1.0, 0.0, 301.06, -199.8159, -615.21, -0.5170),
    ([3], 423.15, 1e7, 1.0, 0.0, 5864.61, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1e6, 1.0, 0.0, 243.31, -462.6493, -1444.48, -0.9745),
    ([4], 548.15, 1e7, 1.0, 0.0, 4475.52, -5208.2323, -17111.90, -17.4778),
    ([1,2], 298.15, 2e6, 0.50, 0.03, 822.09, -47.8709, -216.35, -0.4103),
    ([1,2], 298.15, 8e6, 0.25, 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
    ([1,2], 298.15, 8e6, 0.50, 0.03, 3431.49, -177.2957, -837.18, -1.7182),
    ([1,2], 298.15, 8e6, 0.75, 0.03, 3333.73, -103.8937, -651.16, -1.5698),
    ([2,3], 423.15, 2e6, 0.50, 0.0, 596.37, -169.1060, -580.44, -0.5830),
    ([2,3], 423.15, 8e6, 0.25, 0.0, 3259.66, -1287.0971, -4100.81, -4.1349),
    ([2,3], 423.15, 8e6, 0.50, 0.0, 2751.76, -706.2933, -2441.60, -2.6569),
    ([2,3], 423.15, 8e6, 0.75, 0.0, 2483.84, -339.8320, -1374.14, -1.7414),
    ([3,4], 548.15, 2e6, 0.50, 0.0, 491.64, -512.7661, -1676.75, -1.2304),
    ([3,4], 548.15, 8e6, 0.25, 0.0, 3525.82, -3623.4371, -11748.81, -10.6481),
    ([3,4], 548.15, 8e6, 0.50, 0.0, 2820.63, -2363.0848, -7785.79, -6.7525),
    ([3,4], 548.15, 8e6, 0.75, 0.0, 2363.49, -1472.5881, -5068.77, -4.4211)
]

@testset "Frozen public reference states" begin
    for (ids, T, P, fraction, kij, rho, A, H, S) in PUBLIC_ROWS
        m, sigma, epsilon, masses, k = inputs(ids, kij)
        x = length(ids) == 1 ? [1.0] : [fraction, 1 - fraction]
        s = evaluate_state(T, P, x, m, sigma, epsilon, masses, k, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=5e-4, atol=0.02)
        @test isapprox(s.Ares_J_mol, A; rtol=5e-4, atol=0.05)
        @test isapprox(s.Hres_J_mol, H; rtol=5e-4, atol=0.10)
        @test isapprox(s.Sres_J_mol_K, S; rtol=1e-3, atol=0.001)
        p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
        @test isapprox(p.P_Pa, P; rtol=1e-8)
        @test isapprox(s.Z, P / (s.rho_mol_m3 * R * T); rtol=1e-8)
        @test isapprox(s.Hres_J_mol,
                       s.Ares_J_mol + T * s.Sres_J_mol_K + R * T * (s.Z - 1);
                       rtol=1e-12, atol=1e-9)
    end
end

@testset "Thermodynamic derivatives and component ordering" begin
    m, sigma, epsilon, masses, k = inputs([1, 2], 0.03)
    x = [0.25, 0.75]
    T, P = 298.15, 8e6
    s = evaluate_state(T, P, x, m, sigma, epsilon, masses, k, "stable")
    rho = s.rho_mol_m3
    dr = rho * 1e-5
    ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, k).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, k).Ares_J_mol
    @test isapprox(s.Z - 1, rho * (ap - am) / (2 * dr * R * T); rtol=2e-7)

    dt = T * 1e-5
    ap = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, k).Ares_J_mol
    am = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, k).Ares_J_mol
    @test isapprox(s.Sres_J_mol_K, -(ap - am) / (2 * dt); rtol=2e-7)

    # Differentiate total residual Helmholtz energy with respect to amount,
    # holding volume, temperature and the other component amount fixed.
    h = 1e-6
    for i in 1:2
        xp, xm = copy(x), copy(x)
        xp[i] += h
        xm[i] -= h
        fp = (1 + h) * evaluate_pressure(
            T, rho * (1 + h), xp / (1 + h), m, sigma, epsilon, k).Ares_J_mol
        fm = (1 - h) * evaluate_pressure(
            T, rho * (1 - h), xm / (1 - h), m, sigma, epsilon, k).Ares_J_mol
        numerical_mu = (fp - fm) / (2 * h * R * T)
        @test isapprox(numerical_mu, s.lnphi[i] + log(s.Z); rtol=2e-6, atol=1e-8)
    end

    reverse_state = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                                   reverse(epsilon), reverse(masses), k[[2,1],[2,1]], "stable")
    @test isapprox(reverse_state.rho_mol_m3, rho; rtol=1e-12)
    @test isapprox(reverse(reverse_state.lnphi), s.lnphi; rtol=1e-11, atol=1e-12)

    zero_state = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test zero_state.P_Pa == 0
    @test zero_state.Z == 1
    @test zero_state.Ares_J_mol == 0
    dilute = evaluate_pressure(T, 1e-6, x, m, sigma, epsilon, k)
    @test isapprox(dilute.Z, 1; atol=1e-8)
end

@testset "Liquid-vapor equilibrium" begin
    m, sigma, epsilon, masses, k = inputs([1, 2], 0.03)
    T = 110.0
    x = [0.2, 0.8]
    b = bubble_point(T, x, m, sigma, epsilon, masses, k)
    @test b.converged
    if b.converged
        @test sum(b.y_vapor) ≈ 1
        @test all(v -> 0 < v < 1, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        L = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, masses, k, "liquid")
        V = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, masses, k, "vapor")
        @test maximum(abs.(log.(x) + L.lnphi - log.(b.y_vapor) - V.lnphi)) < 1e-7
        @test isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-7)
        @test isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-7)
    end

    endpoint = bubble_point(T, [0.0, 1.0], m, sigma, epsilon, masses, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end

@testset "Validation" begin
    m, sigma, epsilon, masses, k = inputs([1, 2], 0.03)
    @test_throws ArgumentError evaluate_pressure(0, 1, [0.2,0.8], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(100, -1, [0.2,0.8], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(100, 1, [0.2,0.7], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(100, 1, [-0.2,1.2], m, sigma, epsilon, k)
    @test_throws DimensionMismatch evaluate_pressure(100, 1, [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_state(100, 0, [0.2,0.8], m, sigma, epsilon, masses, k, "stable")
    @test_throws ArgumentError evaluate_state(100, 1e5, [0.2,0.8], m, sigma, epsilon, masses, k, "unknown")
    @test_throws ArgumentError evaluate_pressure(100, 1, [0.2,0.8], m, sigma, epsilon, [0.0 0.1; 0.2 0.0])
end