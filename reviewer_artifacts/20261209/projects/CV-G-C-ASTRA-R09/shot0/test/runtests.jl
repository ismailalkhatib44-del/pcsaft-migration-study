using Test
using GrossPCSAFT

@testset "Input validation" begin
    m, s, e = [1.0], [3.7039], [150.03]
    k = zeros(1, 1)
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], m, s, e, [16.0425], k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [1.0], m, s, e, [16.0425], k, "other")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5, 0.5], [1.0, 2.0], [3.0, 4.0],
        [100.0, 200.0], [0.0 0.1; 0.2 0.0])
end

@testset "Zero density and hard-sphere limit" begin
    p = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test p.converged
    @test p.P_Pa == 0.0
    @test p.Z == 1.0
    @test p.Ares_J_mol == 0.0

    # epsilon=0 removes dispersion and fixes d=0.88*sigma.
    T = 300.0
    eta = 0.23
    diameter = 0.88 * 3.7
    rho = eta / ((N_A * 1.0e-30) * pi / 6.0 * diameter^3)
    p = evaluate_pressure(T, rho, [1.0], [1.0], [3.7], [0.0], zeros(1, 1))
    Zcs = (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3
    acs = (4.0 * eta - 3.0 * eta^2) / (1.0 - eta)^2
    @test isapprox(p.Z, Zcs; rtol=2.0e-13)
    @test isapprox(p.Ares_J_mol / (R * T), acs; rtol=2.0e-13)
end

@testset "Thermodynamic identities and component symmetry" begin
    T, P = 300.0, 2.0e6
    x = [0.4, 0.6]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    energy = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    k = [0.0 0.03; 0.03 0.0]
    q = evaluate_state(T, P, x, m, sigma, energy, mass, k, "stable")
    @test q.converged
    p = evaluate_pressure(T, q.rho_mol_m3, x, m, sigma, energy, k)
    @test isapprox(p.P_Pa, P; rtol=3.0e-9)
    @test isapprox(q.Z, P / (q.rho_mol_m3 * R * T); rtol=3.0e-9)
    @test isapprox(q.Gres_J_mol,
                   q.Hres_J_mol - T * q.Sres_TP_J_mol_K; atol=1.0e-8)
    @test isapprox(sum(x .* q.lnphi), q.Gres_J_mol / (R * T); atol=1.0e-12)
    @test isapprox(q.Sres_TP_J_mol_K,
                   q.Sres_J_mol_K + R * log(q.Z); atol=1.0e-12)

    h = 1.0e-4
    rho = q.rho_mol_m3
    plus = evaluate_pressure(T, rho * (1 + h), x, m, sigma, energy, k)
    minus = evaluate_pressure(T, rho * (1 - h), x, m, sigma, energy, k)
    zfd = 1 + (plus.Ares_J_mol - minus.Ares_J_mol) / (2h * R * T)
    @test isapprox(q.Z, zfd; atol=2.0e-8)

    ht = 0.01
    plusT = evaluate_pressure(T + ht, rho, x, m, sigma, energy, k)
    minusT = evaluate_pressure(T - ht, rho, x, m, sigma, energy, k)
    daT = (plusT.Ares_J_mol / (R * (T + ht)) -
           minusT.Ares_J_mol / (R * (T - ht))) / (2ht)
    hfd = R * T * (-T * daT + q.Z - 1)
    @test isapprox(q.Hres_J_mol, hfd; rtol=2.0e-7, atol=1.0e-5)

    qr = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                        reverse(energy), reverse(mass), k, "stable")
    @test isapprox(qr.rho_mol_m3, q.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(qr.lnphi, reverse(q.lnphi); rtol=1.0e-10, atol=1.0e-12)

    endpoint = evaluate_state(T, P, [0.0, 1.0], m, sigma, energy, mass, k, "stable")
    pure = evaluate_state(T, P, [1.0], [m[2]], [sigma[2]], [energy[2]],
                          [mass[2]], zeros(1, 1), "stable")
    @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(endpoint.lnphi[2], pure.lnphi[1]; atol=1.0e-11)
    @test all(isfinite, endpoint.lnphi)
end

@testset "Supplied rounded public reference states" begin
    parameters = [
        (m=1.2414, sigma=3.2992, energy=89.223, mass=28.0134),
        (m=1.0000, sigma=3.7039, energy=150.030, mass=16.0425),
        (m=2.0020, sigma=3.6184, energy=208.110, mass=44.0956),
        (m=3.0576, sigma=3.7983, energy=236.770, mass=86.1754)
    ]
    # Component indices, T/K, P/Pa, x1, kij, followed by the rounded
    # reference rho, Z, Ares, Hres and same-density Sres.
    rows = [
        (1, 0, 298.15, 1e6, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
        (1, 0, 298.15, 1e7, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
        (2, 0, 298.15, 1e6, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
        (2, 0, 298.15, 1e7, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
        (3, 0, 423.15, 1e6, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
        (3, 0, 423.15, 1e7, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
        (4, 0, 548.15, 1e6, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
        (4, 0, 548.15, 1e7, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
        (1, 2, 298.15, 2e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
        (1, 2, 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
        (1, 2, 298.15, 8e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
        (1, 2, 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
        (2, 3, 423.15, 2e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
        (2, 3, 423.15, 8e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
        (2, 3, 423.15, 8e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
        (2, 3, 423.15, 8e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
        (3, 4, 548.15, 2e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
        (3, 4, 548.15, 8e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
        (3, 4, 548.15, 8e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
        (3, 4, 548.15, 8e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
    ]
    for row in rows
        i, j, T, P, x1, interaction, erho, eZ, eA, eH, eS = row
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1 - x1]
        k = j == 0 ? zeros(1, 1) : [0.0 interaction; interaction 0.0]
        mm = [parameters[c].m for c in ids]
        ss = [parameters[c].sigma for c in ids]
        ee = [parameters[c].energy for c in ids]
        masses = [parameters[c].mass for c in ids]
        q = evaluate_state(T, P, x, mm, ss, ee, masses, k, "stable")
        @test q.converged
        @test isapprox(q.rho_mol_m3, erho; rtol=3e-4, atol=0.03)
        @test isapprox(q.Z, eZ; rtol=3e-4, atol=6e-5)
        @test isapprox(q.Ares_J_mol, eA; rtol=5e-4, atol=0.08)
        @test isapprox(q.Hres_J_mol, eH; rtol=5e-4, atol=0.15)
        @test isapprox(q.Sres_J_mol_K, eS; rtol=8e-4, atol=0.002)
    end
end

@testset "Vapor-liquid coexistence closure" begin
    pure = bubble_point(150.0, [1.0], [1.0], [3.7039], [150.03],
                        [16.0425], zeros(1, 1))
    @test pure.converged
    if pure.converged
        @test pure.P_Pa > 0.0
        @test pure.rho_liquid_mol_m3 > pure.rho_vapor_mol_m3
        l = evaluate_state(150.0, pure.P_Pa, [1.0], [1.0], [3.7039],
                           [150.03], [16.0425], zeros(1, 1), "liquid")
        v = evaluate_state(150.0, pure.P_Pa, [1.0], [1.0], [3.7039],
                           [150.03], [16.0425], zeros(1, 1), "vapor")
        @test isapprox(l.lnphi[1], v.lnphi[1]; atol=3e-7)
    end

    T = 300.0
    x = [0.5, 0.5]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    energy = [208.11, 236.77]
    masses = [44.0956, 86.1754]
    k = zeros(2, 2)
    b = bubble_point(T, x, m, sigma, energy, masses, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x, m, sigma, energy, k)
        pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor, m, sigma, energy, k)
        @test isapprox(pl.P_Pa, b.P_Pa; rtol=1e-7, atol=1e-3)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol=1e-7, atol=1e-3)
        l = evaluate_state(T, b.P_Pa, x, m, sigma, energy, masses, k, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, energy, masses, k, "vapor")
        @test maximum(abs.(log.(x) + l.lnphi -
                           log.(b.y_vapor) - v.lnphi)) < 3e-7
    end
end