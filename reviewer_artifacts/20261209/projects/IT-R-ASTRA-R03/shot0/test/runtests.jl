using Test
using TitanPCSAFT

const PARAMS = (
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770),
)

function inputs(indices, x; k=0.0)
    rows = [PARAMS[i] for i in indices]
    M = [v[1] for v in rows]
    m = [v[2] for v in rows]
    s = [v[3] for v in rows]
    e = [v[4] for v in rows]
    K = zeros(length(rows), length(rows))
    if length(rows) == 2
        K[1, 2] = K[2, 1] = k
    end
    return x, m, s, e, M, K
end

@testset "Validation and ideal limit" begin
    x, m, s, e, M, K = inputs([2], [1.0])
    z = evaluate_pressure(300.0, 0.0, x, m, s, e, K)
    @test z.P_Pa == 0
    @test z.Z == 1
    @test z.Ares_J_mol == 0
    @test_throws ArgumentError evaluate_state(0, 1e5, x, m, s, e, M, K, "stable")
    @test_throws ArgumentError evaluate_state(300, -1, x, m, s, e, M, K, "stable")
    @test_throws ArgumentError evaluate_state(300, 1e5, [0.7], m, s, e, M, K, "stable")
    @test_throws ArgumentError evaluate_state(300, 1e5, x, m, s, e, M, K, "unknown")
    @test_throws ArgumentError evaluate_pressure(300, -1, x, m, s, e, K)
    dilute = evaluate_state(300, 0.1, x, m, s, e, M, K, "stable")
    @test isapprox(dilute.Z, 1; atol=1e-7)
    @test maximum(abs.(dilute.lnphi)) < 1e-7
end

@testset "Thermodynamic identities and component ordering" begin
    x, m, s, e, M, K = inputs([1, 2], [0.27, 0.73]; k=0.03)
    T, P = 298.15, 8e6
    a = evaluate_state(T, P, x, m, s, e, M, K, "stable")
    p = evaluate_pressure(T, a.rho_mol_m3, x, m, s, e, K)
    @test a.converged && p.converged
    @test isapprox(p.P_Pa, P; rtol=2e-8)
    @test isapprox(P, a.rho_mol_m3 * R * T * a.Z; rtol=2e-8)
    @test isapprox(a.Hres_J_mol,
        a.Ares_J_mol + T * a.Sres_J_mol_K + R * T * (a.Z - 1);
        atol=1e-9)

    dr = a.rho_mol_m3 * 1e-5
    am = evaluate_pressure(T, a.rho_mol_m3 - dr, x, m, s, e, K)
    ap = evaluate_pressure(T, a.rho_mol_m3 + dr, x, m, s, e, K)
    zd = 1 + a.rho_mol_m3 *
         (ap.Ares_J_mol - am.Ares_J_mol) / (2 * dr * R * T)
    @test isapprox(zd, a.Z; rtol=1e-7)

    dt = T * 1e-5
    atminus = evaluate_pressure(T - dt, a.rho_mol_m3, x, m, s, e, K)
    atplus = evaluate_pressure(T + dt, a.rho_mol_m3, x, m, s, e, K)
    sd = -(atplus.Ares_J_mol - atminus.Ares_J_mol) / (2 * dt)
    @test isapprox(sd, a.Sres_J_mol_K; rtol=1e-7, atol=1e-7)

    b = evaluate_state(T, P, reverse(x), reverse(m), reverse(s),
                       reverse(e), reverse(M), K[end:-1:1, end:-1:1], "stable")
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-11)
    @test isapprox(a.lnphi, reverse(b.lnphi); rtol=1e-9, atol=1e-11)
    g = sum(x .* a.lnphi)
    @test isapprox(g, a.Ares_J_mol / (R * T) + a.Z - 1 - log(a.Z);
                   atol=1e-12)

    pure = evaluate_state(T, P, [1.0], [m[1]], [s[1]], [e[1]], [M[1]],
                          zeros(1, 1), "stable")
    endpoint = evaluate_state(T, P, [1.0, 0.0], m, s, e, M, K, "stable")
    @test isapprox(endpoint.Z, pure.Z; rtol=1e-11)
    @test isapprox(endpoint.lnphi[1], pure.lnphi[1]; atol=1e-10)
end

# Frozen displayed reference values are used only in tests.
# Columns: rho, Z, Ares, Hres, Sres.
const EXPECTED = [
    404.64  .9969    -7.9182    -68.22    -.1768
    4062.73 .9929   -50.5755   -608.18   -1.8113
    411.07  .9813   -46.8815   -163.74    -.2367
    4815.90 .8376  -478.8895  -1693.05   -2.7223
    301.06  .9441  -199.8159   -615.21    -.5170
    5864.61 .4847 -2836.5004  -8681.56   -9.5284
    243.31  .9018  -462.6493  -1444.48    -.9745
    4475.52 .4903 -5208.2323 -17111.90  -17.4778
    822.09  .9814   -47.8709   -216.35    -.4103
    3561.67 .9061  -269.2326  -1067.81   -1.8976
    3431.49 .9405  -177.2957   -837.18   -1.7182
    3333.73 .9680  -103.8937   -651.16   -1.5698
    596.37  .9532  -169.1060   -580.44    -.5830
    3259.66 .6976 -1287.0971  -4100.81   -4.1349
    2751.76 .8263  -706.2933  -2441.60   -2.6569
    2483.84 .9155  -339.8320  -1374.14   -1.7414
    491.64  .8926  -512.7661  -1676.75   -1.2304
    3525.82 .4978 -3623.4371 -11748.81  -10.6481
    2820.63 .6223 -2363.0848  -7785.79   -6.7525
    2363.49 .7427 -1472.5881  -5068.77   -4.4211
]

@testset "Twenty frozen public reference states" begin
    cases = Tuple[]
    for (i, T) in ((1, 298.15), (2, 298.15), (3, 423.15), (4, 548.15))
        for P in (1e6, 1e7)
            push!(cases, (T, P, inputs([i], [1.0])))
        end
    end
    for (ids, T, k) in (([1, 2], 298.15, 0.03),
                        ([2, 3], 423.15, 0.0),
                        ([3, 4], 548.15, 0.0))
        for (P, x1) in ((2e6, 0.5), (8e6, 0.25), (8e6, 0.5), (8e6, 0.75))
            push!(cases, (T, P, inputs(ids, [x1, 1 - x1]; k=k)))
        end
    end
    for (i, case) in enumerate(cases)
        T, P, pars = case
        v = evaluate_state(T, P, pars..., "stable")
        actual = [v.rho_mol_m3, v.Z, v.Ares_J_mol,
                  v.Hres_J_mol, v.Sres_J_mol_K]
        for j in 1:5
            @test isapprox(actual[j], EXPECTED[i, j]; rtol=0.003, atol=0.004)
        end
    end
end

@testset "Titan binary phases and bubble equilibrium" begin
    x, m, s, e, M, K = inputs([1, 2], [0.2, 0.8]; k=0.03)
    l = evaluate_state(90.0, 1.5e5, x, m, s, e, M, K, "liquid")
    v = evaluate_state(90.0, 1.5e5, x, m, s, e, M, K, "vapor")
    @test l.rho_mol_m3 > v.rho_mol_m3
    b = bubble_point(110.0, x, m, s, e, M, K)
    @test b.converged
    @test b.P_Pa > 0
    @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
    @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
    lp = evaluate_state(110.0, b.P_Pa, x, m, s, e, M, K, "liquid")
    vp = evaluate_state(110.0, b.P_Pa, b.y_vapor, m, s, e, M, K, "vapor")
    @test maximum(abs.(log.(x) + lp.lnphi -
                       log.(b.y_vapor) - vp.lnphi)) < 1e-6
end