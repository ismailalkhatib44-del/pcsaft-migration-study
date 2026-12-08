using Test
using TitanPCSAFT

const MM = [1.2414, 1.0000, 2.0020, 3.0576]
const SS = [3.2992, 3.7039, 3.6184, 3.7983]
const EE = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

# Frozen public validation rows. These are test fixtures only.
# (components, T/K, P/Pa, x1, kij, density, Ares, Hres, Sres)
const REFERENCE = [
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

@testset "Frozen public states" begin
    for (ids, T, P, x1, k, rho, ar, hr, sr) in REFERENCE
        nc = length(ids)
        x = nc == 1 ? [1.0] : [x1, 1 - x1]
        K = nc == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
        q = evaluate_state(T, P, x, MM[ids], SS[ids], EE[ids], MW[ids], K, "stable")
        @test q.converged
        @test isapprox(q.rho_mol_m3, rho; rtol = 3e-3, atol = 0.02)
        @test isapprox(q.Ares_J_mol, ar; rtol = 5e-3, atol = 0.03)
        @test isapprox(q.Hres_J_mol, hr; rtol = 1e-2, atol = 0.1)
        @test isapprox(q.Sres_J_mol_K, sr; rtol = 1e-2, atol = 0.002)
        p = evaluate_pressure(T, q.rho_mol_m3, x, MM[ids], SS[ids], EE[ids], K)
        @test isapprox(p.P_Pa, P; rtol = 2e-8)
        @test isapprox(q.Hres_J_mol,
            q.Ares_J_mol + T*q.Sres_J_mol_K + R*T*(q.Z - 1);
            rtol = 2e-12, atol = 1e-9)
    end
end

@testset "Thermodynamic derivatives and component order" begin
    ids = [1, 2]
    x = [0.3, 0.7]
    K = [0.0 0.03; 0.03 0.0]
    T, P = 280.0, 4e6
    q = evaluate_state(T, P, x, MM[ids], SS[ids], EE[ids], MW[ids], K, "stable")
    rho = q.rho_mol_m3
    h = rho * 1e-4
    am = evaluate_pressure(T, rho-h, x, MM[ids], SS[ids], EE[ids], K).Ares_J_mol
    ap = evaluate_pressure(T, rho+h, x, MM[ids], SS[ids], EE[ids], K).Ares_J_mol
    @test isapprox(q.Z - 1, rho*(ap-am)/(2h*R*T); rtol = 2e-5, atol = 1e-8)
    dt = T * 1e-4
    am = evaluate_pressure(T-dt, rho, x, MM[ids], SS[ids], EE[ids], K).Ares_J_mol
    ap = evaluate_pressure(T+dt, rho, x, MM[ids], SS[ids], EE[ids], K).Ares_J_mol
    @test isapprox(q.Sres_J_mol_K, -(ap-am)/(2dt); rtol = 2e-6, atol = 1e-7)
    reversed = evaluate_state(T, P, reverse(x), reverse(MM[ids]),
        reverse(SS[ids]), reverse(EE[ids]), reverse(MW[ids]), K, "stable")
    @test isapprox(q.rho_mol_m3, reversed.rho_mol_m3; rtol = 1e-10)
    @test all(isapprox.(q.lnphi, reverse(reversed.lnphi); rtol = 1e-9, atol = 1e-10))
    dilute = evaluate_pressure(300.0, 1e-7, [1.0], [1.0], [3.7], [150.0], zeros(1,1))
    @test abs(dilute.Z - 1) < 1e-9
    @test abs(dilute.Ares_J_mol) < 1e-6
end

@testset "Binary bubble and pure endpoint" begin
    ids = [1, 2]
    K = [0.0 0.03; 0.03 0.0]
    for x in ([0.2, 0.8], [0.0, 1.0])
        b = bubble_point(110.0, x, MM[ids], SS[ids], EE[ids], MW[ids], K)
        @test b.converged
        @test b.P_Pa > 0
        @test isapprox(sum(b.y_vapor), 1.0; atol = 1e-12)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.0, b.P_Pa, x, MM[ids], SS[ids], EE[ids], MW[ids], K, "liquid")
        v = evaluate_state(110.0, b.P_Pa, b.y_vapor, MM[ids], SS[ids], EE[ids], MW[ids], K, "vapor")
        for i in 1:2
            if x[i] > 0
                @test abs(log(x[i]) + l.lnphi[i] -
                          log(b.y_vapor[i]) - v.lnphi[i]) < 2e-7
            end
        end
    end
end

@testset "Invalid inputs" begin
    args = ([1.0], [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, args...)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, args...)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0,
        [0.5], [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0,
        [0.5,0.5], [1.0,1.0], [3.7,3.7], [150.0,150.0], [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 1e5,
        [1.0], [1.0], [3.7], [150.0], [16.0], zeros(1,1), "unknown")
end