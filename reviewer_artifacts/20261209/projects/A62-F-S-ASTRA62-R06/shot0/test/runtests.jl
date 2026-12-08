using Test
using PCSAFT

const Rgas = 8.31446261815324
const purek = zeros(1, 1)
const bin_k = [0.0 0.03; 0.03 0.0]
const m_all = [1.2414, 1.0000, 2.0020, 3.0576]
const sig_all = [3.2992, 3.7039, 3.6184, 3.7983]
const eps_all = [89.223, 150.030, 208.110, 236.770]
const mass_all = [28.0134, 16.0425, 44.0956, 86.1754]

@testset "Public homogeneous references" begin
    # Component index, temperature, pressure in bar, density, Z, A, H, S.
    pure_cases = [
        (1, 298.15, 10, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
        (1, 298.15, 100, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
        (2, 298.15, 10, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
        (2, 298.15, 100, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
        (3, 423.15, 10, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
        (3, 423.15, 100, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
        (4, 548.15, 10, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
        (4, 548.15, 100, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778)
    ]
    binary_cases = [
        (1, 298.15, 20, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
        (1, 298.15, 80, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
        (1, 298.15, 80, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
        (1, 298.15, 80, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
        (2, 423.15, 20, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
        (2, 423.15, 80, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
        (2, 423.15, 80, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
        (2, 423.15, 80, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
        (3, 548.15, 20, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
        (3, 548.15, 80, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
        (3, 548.15, 80, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
        (3, 548.15, 80, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
    ]

    function check_reference(ids, t, bar, x, k, rho, Z, A, H, S)
        m, s, e, mw = m_all[ids], sig_all[ids], eps_all[ids], mass_all[ids]
        p = bar * 1.0e5
        a = evaluate_state(t, p, x, m, s, e, mw, k, "stable")
        @test a.converged
        @test isapprox(a.rho_mol_m3, rho; rtol=3e-4, atol=0.02)
        @test isapprox(a.Z, Z; atol=3e-4)
        @test isapprox(a.Ares_J_mol, A; rtol=7e-4, atol=0.03)
        @test isapprox(a.Hres_J_mol, H; rtol=7e-4, atol=0.05)
        @test isapprox(a.Sres_J_mol_K, S; rtol=7e-4, atol=0.0005)
        fixed = evaluate_pressure(t, a.rho_mol_m3, x, m, s, e, k)
        @test isapprox(fixed.P_Pa, p; rtol=1e-10)
        @test isapprox(fixed.Ares_J_mol, a.Ares_J_mol; rtol=1e-11)
        @test isapprox(sum(x .* a.lnphi),
                       a.Ares_J_mol / (Rgas * t) + a.Z - 1 - log(a.Z);
                       atol=2e-12)
        @test isapprox(a.Hres_J_mol,
                       a.Ares_J_mol + t * a.Sres_J_mol_K +
                       Rgas * t * (a.Z - 1); atol=1e-8)
    end

    for (i, t, p, rho, Z, A, H, S) in pure_cases
        check_reference([i], t, p, [1.0], purek, rho, Z, A, H, S)
    end
    for (i, t, p, x1, rho, Z, A, H, S) in binary_cases
        k = i == 1 ? bin_k : zeros(2, 2)
        check_reference([i, i + 1], t, p, [x1, 1 - x1], k,
                        rho, Z, A, H, S)
    end
end

@testset "Independent derivative and symmetry checks" begin
    m, s = m_all[1:2], sig_all[1:2]
    e, mw = eps_all[1:2], mass_all[1:2]
    x = [0.37, 0.63]
    t, p = 235.0, 4.0e6
    a = evaluate_state(t, p, x, m, s, e, mw, bin_k, "stable")
    b = evaluate_state(t, p, reverse(x), reverse(m), reverse(s),
                       reverse(e), reverse(mw), bin_k, "stable")
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-11)
    @test isapprox(a.lnphi, reverse(b.lnphi); atol=1e-10)
    rho = a.rho_mol_m3
    h = 1e-5
    function energy(T, r, z)
        return evaluate_pressure(T, r, z, m, s, e, bin_k).Ares_J_mol
    end
    dz = (energy(t, rho * (1 + h), x) - energy(t, rho * (1 - h), x)) /
         (2 * h * Rgas * t)
    @test isapprox(dz, a.Z - 1; atol=1e-8)
    ds = -(energy(t * (1 + h), rho, x) - energy(t * (1 - h), rho, x)) /
         (2 * h * t)
    @test isapprox(ds, a.Sres_J_mol_K; atol=1e-7)
    dx = (energy(t, rho, x + [h, -h]) - energy(t, rho, x + [-h, h])) /
         (2 * h * Rgas * t)
    @test isapprox(dx, a.lnphi[1] - a.lnphi[2]; atol=1e-8)
    vacuum = evaluate_pressure(t, 0.0, x, m, s, e, bin_k)
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0
end

@testset "Bubble equilibrium" begin
    m, s = m_all[3:4], sig_all[3:4]
    e, mw = eps_all[3:4], mass_all[3:4]
    k = zeros(2, 2)
    x = [0.4, 0.6]
    t = 325.0
    b = bubble_point(t, x, m, s, e, mw, k)
    @test b.converged
    if b.converged
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.y_vapor[1] > x[1]
        l = evaluate_state(t, b.P_Pa, x, m, s, e, mw, k, "liquid")
        v = evaluate_state(t, b.P_Pa, b.y_vapor, m, s, e, mw, k, "vapor")
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
        @test isapprox(log.(x) + l.lnphi,
                       log.(b.y_vapor) + v.lnphi; atol=5e-7)
    end
end

@testset "Invalid inputs" begin
    @test_throws ArgumentError evaluate_pressure(
        0.0, 10.0, [1.0], [1.0], [3.7], [150.0], purek)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0], purek)
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], [1.0], [3.7], [150.0], [16.0], purek, "stable")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.9], [1.0], [3.7], [150.0], purek)
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 100.0, [1.0], [1.0], [3.7, 4.0], [150.0], purek)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 2.0], [3.7, 4.0],
        [150.0, 200.0], [0.0 0.03; 0.04 0.0])
end