using Test
using TitanPCSAFT

const M = [28.0134, 16.0425, 44.0956, 86.1754]
const SEG = [1.2414, 1.0, 2.0020, 3.0576]
const SIG = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSK = [89.223, 150.030, 208.110, 236.770]

# Rounded observations supplied in the frozen public reference.
# Columns: molar density, Z, Ares, Hres, Sres(T,rho).
const REFERENCE = [
    404.64  0.9969   -7.9182    -68.22    -0.1768;
    4062.73 0.9929  -50.5755   -608.18    -1.8113;
    411.07  0.9813  -46.8815   -163.74    -0.2367;
    4815.90 0.8376 -478.8895  -1693.05    -2.7223;
    301.06  0.9441 -199.8159   -615.21    -0.5170;
    5864.61 0.4847 -2836.5004 -8681.56    -9.5284;
    243.31  0.9018 -462.6493  -1444.48    -0.9745;
    4475.52 0.4903 -5208.2323 -17111.90  -17.4778;
    822.09  0.9814  -47.8709   -216.35    -0.4103;
    3561.67 0.9061 -269.2326  -1067.81    -1.8976;
    3431.49 0.9405 -177.2957   -837.18    -1.7182;
    3333.73 0.9680 -103.8937   -651.16    -1.5698;
    596.37  0.9532 -169.1060   -580.44    -0.5830;
    3259.66 0.6976 -1287.0971 -4100.81    -4.1349;
    2751.76 0.8263 -706.2933  -2441.60    -2.6569;
    2483.84 0.9155 -339.8320  -1374.14    -1.7414;
    491.64  0.8926 -512.7661  -1676.75    -1.2304;
    3525.82 0.4978 -3623.4371 -11748.81  -10.6481;
    2820.63 0.6223 -2363.0848 -7785.79    -6.7525;
    2363.49 0.7427 -1472.5881 -5068.77    -4.4211
]

@testset "Frozen public states" begin
    cases = NamedTuple[]
    for (i, T) in enumerate((298.15, 298.15, 423.15, 548.15))
        for P in (1e6, 1e7)
            push!(cases, (ids=[i], T=T, P=P, x=[1.0], k=zeros(1, 1)))
        end
    end
    for (ids, T, interaction) in
        (([1, 2], 298.15, 0.03), ([2, 3], 423.15, 0.0),
         ([3, 4], 548.15, 0.0))
        for (P, f) in ((2e6, 0.5), (8e6, 0.25), (8e6, 0.5), (8e6, 0.75))
            push!(cases, (ids=ids, T=T, P=P, x=[f, 1 - f],
                          k=[0.0 interaction; interaction 0.0]))
        end
    end
    for (j, c) in enumerate(cases)
        ii = c.ids
        s = evaluate_state(c.T, c.P, c.x, SEG[ii], SIG[ii], EPSK[ii],
                           M[ii], c.k, "stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, REFERENCE[j, 1]; rtol=1e-3)
            @test isapprox(s.Z, REFERENCE[j, 2]; atol=2e-4)
            @test isapprox(s.Ares_J_mol, REFERENCE[j, 3]; rtol=2e-3, atol=0.05)
            @test isapprox(s.Hres_J_mol, REFERENCE[j, 4]; rtol=2e-3, atol=0.1)
            @test isapprox(s.Sres_J_mol_K, REFERENCE[j, 5]; rtol=3e-3, atol=0.003)
            p = evaluate_pressure(c.T, s.rho_mol_m3, c.x,
                                  SEG[ii], SIG[ii], EPSK[ii], c.k)
            @test p.converged
            @test isapprox(p.P_Pa, c.P; rtol=3e-8)
            @test isapprox(sum(c.x .* s.lnphi),
                           s.Gres_J_mol / (R * c.T); atol=2e-11)
        end
    end
end

@testset "Thermodynamic derivatives and limits" begin
    x = [0.3, 0.7]
    m = SEG[1:2]
    sig = SIG[1:2]
    e = EPSK[1:2]
    k = [0.0 0.03; 0.03 0.0]
    T, rho = 240.0, 3000.0
    p = evaluate_pressure(T, rho, x, m, sig, e, k)
    h = rho * 1e-5
    am = evaluate_pressure(T, rho - h, x, m, sig, e, k).Ares_J_mol
    ap = evaluate_pressure(T, rho + h, x, m, sig, e, k).Ares_J_mol
    @test isapprox(p.Z, 1 + rho * (ap - am) / (2 * h * R * T); rtol=2e-8)

    s = evaluate_state(T, p.P_Pa, x, m, sig, e, M[1:2], k, "vapor")
    @test s.converged
    if s.converged
        ht = T * 1e-5
        atminus = evaluate_pressure(T - ht, s.rho_mol_m3, x, m, sig, e, k).Ares_J_mol
        atplus = evaluate_pressure(T + ht, s.rho_mol_m3, x, m, sig, e, k).Ares_J_mol
        @test isapprox(s.Sres_J_mol_K, -(atplus - atminus) / (2 * ht);
                       rtol=2e-7, atol=1e-8)
        @test isapprox(s.Hres_J_mol,
            s.Ares_J_mol + T * s.Sres_J_mol_K + R * T * (s.Z - 1);
            atol=1e-9)
        @test isapprox(s.Sres_TP_J_mol_K,
            s.Sres_J_mol_K + R * log(s.Z); atol=1e-12)
    end

    z = evaluate_pressure(T, 0.0, x, m, sig, e, k)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0

    s1 = evaluate_state(298.15, 8e6, x, m, sig, e, M[1:2], k, "stable")
    s2 = evaluate_state(298.15, 8e6, reverse(x), reverse(m), reverse(sig),
                        reverse(e), reverse(M[1:2]), k, "stable")
    @test isapprox(s1.rho_mol_m3, s2.rho_mol_m3; rtol=1e-10)
    @test all(isapprox.(s1.lnphi, reverse(s2.lnphi); atol=1e-10))
end

@testset "Cryogenic phase branches and bubble equilibrium" begin
    x = [0.2, 0.8]
    k = [0.0 0.03; 0.03 0.0]
    l = evaluate_state(90.0, 1.5e5, x, SEG[1:2], SIG[1:2], EPSK[1:2],
                       M[1:2], k, "liquid")
    v = evaluate_state(90.0, 1.5e5, x, SEG[1:2], SIG[1:2], EPSK[1:2],
                       M[1:2], k, "vapor")
    @test l.converged && v.converged
    if l.converged && v.converged
        @test l.rho_mol_m3 > v.rho_mol_m3
    end
    b = bubble_point(110.0, x, SEG[1:2], SIG[1:2], EPSK[1:2], M[1:2], k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        sl = evaluate_state(110.0, b.P_Pa, x, SEG[1:2], SIG[1:2], EPSK[1:2],
                            M[1:2], k, "liquid")
        sv = evaluate_state(110.0, b.P_Pa, b.y_vapor, SEG[1:2], SIG[1:2],
                            EPSK[1:2], M[1:2], k, "vapor")
        @test sl.converged && sv.converged
        @test maximum(abs.(log.(x) + sl.lnphi -
                           log.(b.y_vapor) - sv.lnphi)) < 3e-6
    end
end

@testset "Input errors" begin
    @test_throws ArgumentError evaluate_pressure(
        0.0, 1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        100.0, 1.0, [0.7], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        100.0, 1.0, [-0.2, 1.2], SEG[1:2], SIG[1:2], EPSK[1:2], zeros(2, 2))
    @test_throws ArgumentError evaluate_state(
        100.0, -1.0, [1.0], [1.0], [3.7], [150.0], [16.0], zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_pressure(
        100.0, 1.0, [0.5, 0.5], SEG[1:2], SIG[1:2], EPSK[1:2], [0.0 0.03; 0.04 0.0])
end