using Test
using TitanPCSAFT

const M = [1.2414, 1.0, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSILON = [89.223, 150.030, 208.110, 236.770]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

# Validation fixtures only. Production code contains no public state data.
# T (K), P (Pa), component indices, first mole fraction, kij,
# expected rho, Z, Ares, Hres, and density-reference Sres.
const PUBLIC_ROWS = [
    (298.15, 1e6, 1, 0, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, 1, 0, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, 2, 0, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, 2, 0, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, 3, 0, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, 3, 0, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, 4, 0, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, 4, 0, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, 1, 2, 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, 1, 2, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, 1, 2, 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, 1, 2, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, 2, 3, 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, 2, 3, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, 2, 3, 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, 2, 3, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, 3, 4, 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, 3, 4, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, 3, 4, 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, 3, 4, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "public reference states" begin
    for row in PUBLIC_ROWS
        T, P, i, j, x1, k, rho_ref, z_ref, a_ref, h_ref, s_ref = row
        indices = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        K = zeros(length(indices), length(indices))
        if j != 0
            K[1, 2] = K[2, 1] = k
        end
        s = evaluate_state(T, P, x, M[indices], SIGMA[indices],
                           EPSILON[indices], MASS[indices], K, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho_ref; rtol=3e-4, atol=0.02)
        @test isapprox(s.Z, z_ref; rtol=3e-4, atol=7e-5)
        @test isapprox(s.Ares_J_mol, a_ref; rtol=8e-4, atol=0.06)
        @test isapprox(s.Hres_J_mol, h_ref; rtol=8e-4, atol=0.12)
        @test isapprox(s.Sres_J_mol_K, s_ref; rtol=2e-3, atol=0.001)
        p = evaluate_pressure(T, s.rho_mol_m3, x, M[indices],
                              SIGMA[indices], EPSILON[indices], K)
        @test isapprox(p.P_Pa, P; rtol=3e-8)
    end
end

@testset "thermodynamic consistency and parameterization" begin
    x = [0.37, 0.63]
    m = [1.35, 2.2]
    sigma = [3.21, 3.87]
    epsilon = [110.0, 205.0]
    mass = [25.0, 47.0]
    K = [0.0 0.017; 0.017 0.0]
    T, P = 330.0, 3e6
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")
    rho = s.rho_mol_m3
    dh = 1e-4 * rho
    low = evaluate_pressure(T, rho - dh, x, m, sigma, epsilon, K)
    high = evaluate_pressure(T, rho + dh, x, m, sigma, epsilon, K)
    arho = (high.Ares_J_mol - low.Ares_J_mol) / (2dh)
    @test isapprox(1.0 + rho * arho / (TitanPCSAFT.R * T), s.Z; rtol=2e-7)

    dt = 1e-3 * T
    atminus = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, K).Ares_J_mol
    atplus = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, K).Ares_J_mol
    dAdT = (atplus - atminus) / (2dt)
    @test isapprox(-dAdT, s.Sres_J_mol_K; rtol=3e-5, atol=1e-5)
    @test isapprox(s.Hres_J_mol,
                   s.Ares_J_mol + T * s.Sres_J_mol_K +
                   TitanPCSAFT.R * T * (s.Z - 1.0); rtol=1e-12)
    @test isapprox(s.Gres_J_mol,
                   s.Hres_J_mol - T * s.Sres_PT_J_mol_K; rtol=1e-12)
    @test isapprox(sum(x .* s.lnphi) * TitanPCSAFT.R * T,
                   s.Gres_J_mol; rtol=1e-12)

    # Component permutation must not change scalar properties.
    t = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                       reverse(epsilon), reverse(mass), K, "stable")
    @test isapprox(t.rho_mol_m3, rho; rtol=1e-10)
    @test isapprox(t.lnphi, reverse(s.lnphi); rtol=1e-10, atol=1e-10)

    # Molar masses affect mass density, not the molar EOS.
    u = evaluate_state(T, P, x, m, sigma, epsilon, 2 .* mass, K, "stable")
    @test u.rho_mol_m3 == s.rho_mol_m3
    @test isapprox(u.rho_kg_m3, 2 * s.rho_kg_m3; rtol=1e-14)
end

@testset "ideal limit, endpoints, and invalid input" begin
    K = zeros(1, 1)
    e = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.7], [150.0], K)
    @test e.P_Pa == 0.0
    @test e.Z == 1.0
    @test e.Ares_J_mol == 0.0
    s = evaluate_state(300.0, 0.01, [1.0], [1.0], [3.7], [150.0],
                       [16.0], K, "vapor")
    @test abs(s.Z - 1.0) < 1e-8
    @test abs(s.lnphi[1]) < 1e-8
    @test abs(s.Hres_J_mol) < 1e-4
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], [1.0], [3.7], [150.0], [16.0], K, "stable")
    @test_throws ArgumentError evaluate_pressure(
        -1.0, 10.0, [1.0], [1.0], [3.7], [150.0], K)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.5], [1.0], [3.7], [150.0], K)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.5, 0.5], [1.0, 1.2], [3.7, 3.2],
        [150.0, 90.0], [0.0 0.1; 0.2 0.0])

    pairK = [0.0 0.03; 0.03 0.0]
    endpoint = evaluate_state(298.15, 1e6, [0.0, 1.0], M[1:2],
                              SIGMA[1:2], EPSILON[1:2], MASS[1:2],
                              pairK, "stable")
    pure = evaluate_state(298.15, 1e6, [1.0], M[2:2], SIGMA[2:2],
                          EPSILON[2:2], MASS[2:2], zeros(1, 1), "stable")
    @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1e-10)
    @test isapprox(endpoint.lnphi[2], pure.lnphi[1]; rtol=1e-10, atol=1e-10)
end

@testset "Titan binary bubble and pure endpoint" begin
    x = [0.2, 0.8]
    K = [0.0 0.03; 0.03 0.0]
    b = bubble_point(110.0, x, M[1:2], SIGMA[1:2],
                     EPSILON[1:2], MASS[1:2], K)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-12)
        @test all(t -> 0 < t < 1, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        L = evaluate_state(110.0, b.P_Pa, x, M[1:2], SIGMA[1:2],
                           EPSILON[1:2], MASS[1:2], K, "liquid")
        V = evaluate_state(110.0, b.P_Pa, b.y_vapor, M[1:2], SIGMA[1:2],
                           EPSILON[1:2], MASS[1:2], K, "vapor")
        @test maximum(abs.(log.(x) .+ L.lnphi .-
                            log.(b.y_vapor) .- V.lnphi)) < 1e-6
        @test isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
    end
    endpoint = bubble_point(110.0, [0.0, 1.0], M[1:2], SIGMA[1:2],
                            EPSILON[1:2], MASS[1:2], K)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        L = evaluate_state(110.0, endpoint.P_Pa, [0.0, 1.0], M[1:2],
                           SIGMA[1:2], EPSILON[1:2], MASS[1:2], K, "liquid")
        V = evaluate_state(110.0, endpoint.P_Pa, [0.0, 1.0], M[1:2],
                           SIGMA[1:2], EPSILON[1:2], MASS[1:2], K, "vapor")
        @test abs(L.lnphi[2] - V.lnphi[2]) < 1e-7
    end
end