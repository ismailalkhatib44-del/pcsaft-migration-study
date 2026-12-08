using Test
using PCSAFT

const MASS = [28.0134, 16.0425, 44.0956, 86.1754]
const SEGMENTS = [1.2414, 1.0000, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const ENERGY = [89.223, 150.030, 208.110, 236.770]

# Supplied public rows, used only for tests.
# Columns: molar density, Z, Ares, Hres, Sres at equal T and density.
const REFERENCE = [
    404.64   0.9969    -7.9182    -68.22    -0.1768
    4062.73  0.9929   -50.5755   -608.18    -1.8113
    411.07   0.9813   -46.8815   -163.74    -0.2367
    4815.90  0.8376  -478.8895  -1693.05    -2.7223
    301.06   0.9441  -199.8159   -615.21    -0.5170
    5864.61  0.4847 -2836.5004  -8681.56    -9.5284
    243.31   0.9018  -462.6493  -1444.48    -0.9745
    4475.52  0.4903 -5208.2323 -17111.90   -17.4778
    822.09   0.9814   -47.8709   -216.35    -0.4103
    3561.67  0.9061  -269.2326  -1067.81    -1.8976
    3431.49  0.9405  -177.2957   -837.18    -1.7182
    3333.73  0.9680  -103.8937   -651.16    -1.5698
    596.37   0.9532  -169.1060   -580.44    -0.5830
    3259.66  0.6976 -1287.0971  -4100.81    -4.1349
    2751.76  0.8263  -706.2933  -2441.60    -2.6569
    2483.84  0.9155  -339.8320  -1374.14    -1.7414
    491.64   0.8926  -512.7661  -1676.75    -1.2304
    3525.82  0.4978 -3623.4371 -11748.81   -10.6481
    2820.63  0.6223 -2363.0848  -7785.79    -6.7525
    2363.49  0.7427 -1472.5881  -5068.77    -4.4211
]

@testset "Supplied public states" begin
    cases = []
    temperatures = [298.15, 298.15, 423.15, 548.15]
    for i in 1:4, pressure in (1.0e6, 1.0e7)
        push!(cases, (temperatures[i], pressure, [1.0], [i], zeros(1, 1)))
    end
    for (ids, T, k) in (([1, 2], 298.15, 0.03),
                        ([2, 3], 423.15, 0.0),
                        ([3, 4], 548.15, 0.0))
        kk = [0.0 k; k 0.0]
        push!(cases, (T, 2.0e6, [0.5, 0.5], ids, kk))
        for x1 in (0.25, 0.5, 0.75)
            push!(cases, (T, 8.0e6, [x1, 1.0 - x1], ids, kk))
        end
    end
    @test length(cases) == 20
    for (i, (T, P, x, ids, kk)) in enumerate(cases)
        s = evaluate_state(T, P, x, SEGMENTS[ids], SIGMA[ids],
                           ENERGY[ids], MASS[ids], kk, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, REFERENCE[i, 1]; rtol = 5.0e-4, atol = 0.02)
        @test isapprox(s.Z, REFERENCE[i, 2]; rtol = 5.0e-4, atol = 6.0e-5)
        @test isapprox(s.Ares_J_mol, REFERENCE[i, 3]; rtol = 2.0e-3, atol = 0.03)
        @test isapprox(s.Hres_J_mol, REFERENCE[i, 4]; rtol = 2.0e-3, atol = 0.1)
        @test isapprox(s.Sres_J_mol_K, REFERENCE[i, 5]; rtol = 3.0e-3, atol = 0.003)
        p = evaluate_pressure(T, s.rho_mol_m3, x, SEGMENTS[ids],
                              SIGMA[ids], ENERGY[ids], kk)
        @test p.converged
        @test isapprox(p.P_Pa, P; rtol = 1.0e-7, atol = 1.0e-3)
    end
end

@testset "Thermodynamic identities and invariance" begin
    T = 350.0
    rho = 2400.0
    x = [0.35, 0.65]
    ids = [2, 3]
    m, sig, ep, mass = SEGMENTS[ids], SIGMA[ids], ENERGY[ids], MASS[ids]
    kk = [0.0 0.012; 0.012 0.0]
    p = evaluate_pressure(T, rho, x, m, sig, ep, kk)
    @test p.converged
    dr = rho * 1.0e-5
    ap = evaluate_pressure(T, rho + dr, x, m, sig, ep, kk).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sig, ep, kk).Ares_J_mol
    z_from_a = 1.0 + rho * (ap - am) / (2.0 * dr * R * T)
    @test isapprox(p.Z, z_from_a; rtol = 2.0e-7, atol = 2.0e-8)

    s = evaluate_state(T, p.P_Pa, x, m, sig, ep, mass, kk, "stable")
    @test s.converged
    rho = s.rho_mol_m3
    dT = T * 1.0e-5
    apT = evaluate_pressure(T + dT, rho, x, m, sig, ep, kk).Ares_J_mol / (R * (T + dT))
    amT = evaluate_pressure(T - dT, rho, x, m, sig, ep, kk).Ares_J_mol / (R * (T - dT))
    aT = (apT - amT) / (2.0 * dT)
    @test isapprox(s.Hres_J_mol / (R * T), -T * aT + s.Z - 1.0;
                   rtol = 2.0e-7, atol = 2.0e-8)
    @test isapprox(s.Sres_J_mol_K, -R * T * aT - s.Ares_J_mol / T;
                   rtol = 2.0e-7, atol = 2.0e-8)
    @test isapprox(s.Gres_J_mol,
                   s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
                   rtol = 1.0e-12, atol = 1.0e-9)
    @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T);
                   rtol = 1.0e-12, atol = 1.0e-12)

    reverse_order = [2, 1]
    sr = evaluate_state(T, p.P_Pa, x[reverse_order], m[reverse_order],
                        sig[reverse_order], ep[reverse_order],
                        mass[reverse_order], kk[reverse_order, reverse_order],
                        "stable")
    @test sr.converged
    @test isapprox(sr.rho_mol_m3, s.rho_mol_m3; rtol = 1.0e-10)
    @test isapprox(sr.lnphi[reverse_order], s.lnphi; rtol = 1.0e-10, atol = 1.0e-10)

    pure = evaluate_state(300.0, 1.0e6, [1.0], [1.0], [3.7039],
                          [150.03], [16.0425], zeros(1, 1), "vapor")
    duplicate = evaluate_state(300.0, 1.0e6, [0.3, 0.7], [1.0, 1.0],
                               [3.7039, 3.7039], [150.03, 150.03],
                               [16.0425, 16.0425], zeros(2, 2), "vapor")
    @test pure.converged && duplicate.converged
    @test isapprox(pure.rho_mol_m3, duplicate.rho_mol_m3; rtol = 1.0e-10)
    @test isapprox(duplicate.lnphi, fill(pure.lnphi[1], 2);
                   atol = 1.0e-11, rtol = 1.0e-10)

    vacuum = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.7039],
                               [150.03], zeros(1, 1))
    @test vacuum.converged
    @test vacuum.Z == 1.0
    @test vacuum.P_Pa == 0.0
    @test vacuum.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1.0e-8, [1.0], [1.0], [3.7039],
                               [150.03], zeros(1, 1))
    @test isapprox(dilute.Z, 1.0; atol = 1.0e-9)
end

@testset "Binary bubble coexistence" begin
    T = 330.0
    x = [0.5, 0.5]
    ids = [3, 4]
    m, sig, ep, mass = SEGMENTS[ids], SIGMA[ids], ENERGY[ids], MASS[ids]
    kk = zeros(2, 2)
    b = bubble_point(T, x, m, sig, ep, mass, kk)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol = 1.0e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x, m, sig, ep, kk)
        pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor, m, sig, ep, kk)
        @test isapprox(pl.P_Pa, pv.P_Pa; rtol = 3.0e-7, atol = 1.0e-3)
        @test maximum(abs.(log.(x) + b.lnphi_liquid -
                           log.(b.y_vapor) - b.lnphi_vapor)) < 3.0e-7
    end
end

@testset "Input validation" begin
    @test_throws ArgumentError evaluate_pressure(
        0.0, 1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.2, 0.2], [1.0, 1.0],
        [3.7, 3.7], [150.0, 150.0], zeros(2, 2))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5, 0.5], [1.0, 1.0],
        [3.7, 3.7], [150.0, 150.0], [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0],
        [16.0], zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [1.0], [1.0], [3.7], [150.0],
        [16.0], zeros(1, 1), "unknown")
end