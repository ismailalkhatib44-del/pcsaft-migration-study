using Test
using TitanPCSAFT

const segment = [1.2414, 1.0000, 2.0020, 3.0576]
const diameter = [3.2992, 3.7039, 3.6184, 3.7983]
const energy = [89.223, 150.030, 208.110, 236.770]
const mass = [28.0134, 16.0425, 44.0956, 86.1754]
const gas_constant = 8.31446261815324

# Supplied public validation data. Each row gives the component indices,
# T in K, P in bar, x1, kij, molar density, Z, Ares, Hres and Sres.
const reference = [
    (1, 0, 298.15, 10.0, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 100.0, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 10.0, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 100.0, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 10.0, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 100.0, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 10.0, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 100.0, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 20.0, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 80.0, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 80.0, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 80.0, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 20.0, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 80.0, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 80.0, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 80.0, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 20.0, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 80.0, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 80.0, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 80.0, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public homogeneous states" begin
    for row in reference
        i, j, T, bar, x1, k, rho, z, a, h, entropy = row
        idx = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        K = j == 0 ? zeros(1, 1) : [0.0 k; k 0.0]
        P = bar * 1.0e5
        m, sigma, e, mw = segment[idx], diameter[idx], energy[idx], mass[idx]
        r = evaluate_state(T, P, x, m, sigma, e, mw, K, "stable")
        @test r.converged
        @test isapprox(r.rho_mol_m3, rho, rtol=5.0e-4, atol=0.02)
        @test isapprox(r.Z, z, atol=3.0e-4)
        @test isapprox(r.Ares_J_mol, a, rtol=2.0e-3, atol=0.05)
        @test isapprox(r.Hres_J_mol, h, rtol=2.0e-3, atol=0.1)
        @test isapprox(r.Sres_J_mol_K, entropy, rtol=2.0e-3, atol=0.001)
        @test length(r.lnphi) == length(x)
        @test all(isfinite, r.lnphi)

        p = evaluate_pressure(T, r.rho_mol_m3, x, m, sigma, e, K)
        @test isapprox(p.P_Pa, P, rtol=1.0e-10)
        @test isapprox(p.Ares_J_mol, r.Ares_J_mol, rtol=1.0e-11)
        @test isapprox(r.Hres_J_mol,
                       r.Ares_J_mol + T * r.Sres_J_mol_K +
                       gas_constant * T * (r.Z - 1.0), atol=1.0e-8)
        @test isapprox(sum(x .* r.lnphi),
                       r.Ares_J_mol / (gas_constant * T) +
                       r.Z - 1.0 - log(r.Z), atol=1.0e-10)
    end
end

@testset "Titan mixture and density branches" begin
    m = segment[1:2]
    sigma = diameter[1:2]
    e = energy[1:2]
    mw = mass[1:2]
    x = [0.2, 0.8]
    K = [0.0 0.03; 0.03 0.0]
    T, P = 90.0, 1.5e5
    l = evaluate_state(T, P, x, m, sigma, e, mw, K, "liquid")
    v = evaluate_state(T, P, x, m, sigma, e, mw, K, "vapor")
    @test l.rho_mol_m3 > v.rho_mol_m3
    @test l.Z < v.Z
    @test isapprox(l.rho_kg_m3, l.rho_mol_m3 * sum(x .* mw) / 1000)
    for r in (l, v)
        p = evaluate_pressure(T, r.rho_mol_m3, x, m, sigma, e, K)
        @test isapprox(p.P_Pa, P, rtol=1.0e-8)
    end

    rev = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                         reverse(e), reverse(mw), K, "liquid")
    @test isapprox(rev.rho_mol_m3, l.rho_mol_m3, rtol=1.0e-10)
    @test isapprox(reverse(rev.lnphi), l.lnphi, atol=1.0e-8)
end

@testset "Helmholtz derivatives" begin
    m, sigma, e = segment[2:3], diameter[2:3], energy[2:3]
    x = [0.35, 0.65]
    K = [0.0 0.012; 0.012 0.0]
    T, rho = 400.0, 2300.0
    d = 1.0e-5
    p = evaluate_pressure(T, rho, x, m, sigma, e, K)
    ap = evaluate_pressure(T, rho * (1.0 + d), x, m, sigma, e, K)
    am = evaluate_pressure(T, rho * (1.0 - d), x, m, sigma, e, K)
    fd = (ap.Ares_J_mol - am.Ares_J_mol) / (2.0 * d * gas_constant * T)
    @test isapprox(fd, p.Z - 1.0, atol=1.0e-8)

    r = evaluate_state(T, p.P_Pa, x, m, sigma, e, mass[2:3], K, "stable")
    tp = evaluate_pressure(T * (1.0 + d), rho, x, m, sigma, e, K)
    tm = evaluate_pressure(T * (1.0 - d), rho, x, m, sigma, e, K)
    ds = -(tp.Ares_J_mol - tm.Ares_J_mol) / (2.0 * d * T)
    @test isapprox(ds, r.Sres_J_mol_K, atol=1.0e-7)

    xp = [x[1] + d, x[2] - d]
    xm = [x[1] - d, x[2] + d]
    cp = evaluate_pressure(T, rho, xp, m, sigma, e, K)
    cm = evaluate_pressure(T, rho, xm, m, sigma, e, K)
    dx = (cp.Ares_J_mol - cm.Ares_J_mol) / (2.0 * d * gas_constant * T)
    @test isapprox(dx, r.lnphi[1] - r.lnphi[2], atol=1.0e-7)
end

@testset "Binary bubble equilibrium" begin
    m, sigma, e, mw = segment[1:2], diameter[1:2], energy[1:2], mass[1:2]
    K = [0.0 0.03; 0.03 0.0]
    T = 110.0
    for x1 in (0.1, 0.3, 0.7)
        x = [x1, 1.0 - x1]
        b = bubble_point(T, x, m, sigma, e, mw, K)
        @test b.converged
        if b.converged
            @test b.P_Pa > 0.0
            @test isapprox(sum(b.y_vapor), 1.0, atol=1.0e-14)
            @test b.y_vapor[1] > x1
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
            l = evaluate_state(T, b.P_Pa, x, m, sigma, e, mw, K, "liquid")
            v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, e, mw, K, "vapor")
            @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3, rtol=1.0e-8)
            @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3, rtol=1.0e-8)
            @test maximum(abs.(log.(x) .+ l.lnphi .-
                               log.(b.y_vapor) .- v.lnphi)) < 1.0e-7
        end
    end
end

@testset "Invalid input rejection" begin
    m, s, e, mw = [1.0], [3.7039], [150.03], [16.0425]
    k = zeros(1, 1)
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(200.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(200.0, 100.0, [0.8], m, s, e, k)
    @test_throws DimensionMismatch evaluate_pressure(200.0, 100.0, [1.0], m, s, e, zeros(2, 2))
    @test_throws ArgumentError evaluate_state(200.0, -1.0, [1.0], m, s, e, mw, k, "stable")
    @test_throws ArgumentError evaluate_state(200.0, 1.0e5, [1.0], m, s, e, mw, k, "unknown")
    @test_throws ArgumentError bubble_point(110.0, [1.0], m, s, e, mw, k)
end