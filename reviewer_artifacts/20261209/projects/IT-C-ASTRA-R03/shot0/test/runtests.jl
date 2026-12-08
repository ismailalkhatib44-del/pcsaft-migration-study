using Test
using TitanPCSAFT

const COMPONENTS = [
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770)
]

function parameters(ids)
    mass = [COMPONENTS[i][1] for i in ids]
    m = [COMPONENTS[i][2] for i in ids]
    sigma = [COMPONENTS[i][3] for i in ids]
    epsilon = [COMPONENTS[i][4] for i in ids]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2 && sort(ids) == [1, 2]
        k[1, 2] = k[2, 1] = 0.03
    end
    return mass, m, sigma, epsilon, k
end

# Supplied rounded public references, used only by tests.
# component indices, T, P, x1, rho, Z, Ares, Hres, Sres(T,rho).
const PUBLIC_CASES = [
    (1, 0, 298.15, 1e6, 1.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1e7, 1.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1e6, 1.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1e7, 1.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1e6, 1.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1e7, 1.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1e6, 1.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1e7, 1.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2e6, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2e6, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Supplied public reference states" begin
    for (i, j, T, P, x1, rho, Z, A, H, S) in PUBLIC_CASES
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1 - x1]
        mass, m, sigma, epsilon, k = parameters(ids)
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=4e-4, atol=0.02)
        @test isapprox(s.Z, Z; atol=2e-4)
        @test isapprox(s.Ares_J_mol, A; rtol=3e-3, atol=0.03)
        @test isapprox(s.Hres_J_mol, H; rtol=4e-3, atol=0.1)
        @test isapprox(s.Sres_J_mol_K, S; rtol=5e-3, atol=0.004)
        q = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
        @test isapprox(q.P_Pa, P; rtol=2e-8, atol=1e-3)
    end
end

@testset "Thermodynamic identities and derivatives" begin
    mass, m, sigma, epsilon, k = parameters([1, 2])
    x = [0.3, 0.7]
    T, P = 298.15, 8e6
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    rho = s.rho_mol_m3
    @test isapprox(s.Hres_J_mol,
                   s.Ares_J_mol + T * s.Sres_J_mol_K + R * T * (s.Z - 1);
                   atol=1e-9)
    @test isapprox(sum(x .* s.lnphi), s.Gres_TP_J_mol / (R * T);
                   atol=2e-12)

    hT = T * 1e-5
    ap = evaluate_pressure(T + hT, rho, x, m, sigma, epsilon, k).Ares_J_mol
    am = evaluate_pressure(T - hT, rho, x, m, sigma, epsilon, k).Ares_J_mol
    @test isapprox(-(ap - am) / (2 * hT), s.Sres_J_mol_K;
                   rtol=2e-7, atol=1e-8)

    hr = rho * 1e-5
    ap = evaluate_pressure(T, rho + hr, x, m, sigma, epsilon, k).Ares_J_mol
    am = evaluate_pressure(T, rho - hr, x, m, sigma, epsilon, k).Ares_J_mol
    @test isapprox(1 + rho * (ap - am) / (2 * hr * R * T), s.Z;
                   rtol=2e-7)

    # Independent particle-number differences at fixed physical volume.
    hn = 1e-5
    for i in 1:2
        np, nm = copy(x), copy(x)
        np[i] += hn
        nm[i] -= hn
        Ntplus, Ntminus = sum(np), sum(nm)
        ap = evaluate_pressure(T, rho * Ntplus, np ./ Ntplus,
                               m, sigma, epsilon, k).Ares_J_mol
        am = evaluate_pressure(T, rho * Ntminus, nm ./ Ntminus,
                               m, sigma, epsilon, k).Ares_J_mol
        mu = (Ntplus * ap - Ntminus * am) / (2 * hn * R * T)
        @test isapprox(mu, s.mu_res_RT[i]; rtol=2e-7, atol=2e-8)
    end

    perm = [2, 1]
    sr = evaluate_state(T, P, x[perm], m[perm], sigma[perm],
                        epsilon[perm], mass[perm], k[perm, perm], "stable")
    @test isapprox(sr.rho_mol_m3, rho; rtol=2e-10)
    @test isapprox(sr.lnphi[perm], s.lnphi; atol=2e-10)
end

@testset "Limits, branches, and validation" begin
    mass, m, sigma, epsilon, k = parameters([2])
    q0 = evaluate_pressure(350.0, 0.0, [1.0], m, sigma, epsilon, k)
    @test q0.P_Pa == 0
    @test q0.Z == 1
    @test q0.Ares_J_mol == 0
    q = evaluate_pressure(350.0, 1e-5, [1.0], m, sigma, epsilon, k)
    @test abs(q.Z - 1) < 1e-6
    @test_throws ArgumentError evaluate_pressure(0.0, 10.0, [1.0],
                                                 m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0],
                                                 m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.8],
                                                 m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m,
                                              sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m,
                                              sigma, epsilon, mass, k, "solid")

    mass, m, sigma, epsilon, k = parameters([1, 2])
    x = [0.2, 0.8]
    v = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, k, "vapor")
    l = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, k, "liquid")
    @test l.rho_mol_m3 > v.rho_mol_m3
    badk = [0.0 0.03; 0.04 0.0]
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, m,
                                                 sigma, epsilon, badk)
end

@testset "Binary equilibrium and pure endpoint" begin
    mass, m, sigma, epsilon, k = parameters([1, 2])
    x = [0.2, 0.8]
    T = 110.0
    b = bubble_point(T, x, m, sigma, epsilon, mass, k)
    @test b.converged
    @test b.P_Pa > 0
    @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
    @test all(v -> 0 < v < 1, b.y_vapor)
    @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
    l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
    v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, k, "vapor")
    residual = log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi
    @test maximum(abs, residual) < 2e-6
    @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=2e-6)
    @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=2e-6)

    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, mass, k)
    @test endpoint.converged
    @test endpoint.y_vapor == [1.0, 0.0]
    lp = evaluate_state(T, endpoint.P_Pa, [1.0, 0.0], m, sigma,
                        epsilon, mass, k, "liquid")
    vp = evaluate_state(T, endpoint.P_Pa, [1.0, 0.0], m, sigma,
                        epsilon, mass, k, "vapor")
    @test isapprox(lp.lnphi[1], vp.lnphi[1]; atol=2e-6)
end