using Test
using FrozenPCSAFT

const MM = [1.2414, 1.0000, 2.0020, 3.0576]
const SS = [3.2992, 3.7039, 3.6184, 3.7983]
const EE = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

# Supplied public observations, used only as regression tests.
# Columns: molar density, total Z, Ares, Hres, Sres at fixed T and density.
const PUBLIC_VALUES = [
    404.64   0.9969    -7.9182     -68.22     -0.1768;
    4062.73  0.9929   -50.5755    -608.18     -1.8113;
    411.07   0.9813   -46.8815    -163.74     -0.2367;
    4815.90  0.8376  -478.8895   -1693.05     -2.7223;
    301.06   0.9441  -199.8159    -615.21     -0.5170;
    5864.61  0.4847 -2836.5004   -8681.56     -9.5284;
    243.31   0.9018  -462.6493   -1444.48     -0.9745;
    4475.52  0.4903 -5208.2323  -17111.90    -17.4778;
    822.09   0.9814   -47.8709    -216.35     -0.4103;
    3561.67  0.9061  -269.2326   -1067.81     -1.8976;
    3431.49  0.9405  -177.2957    -837.18     -1.7182;
    3333.73  0.9680  -103.8937    -651.16     -1.5698;
    596.37   0.9532  -169.1060    -580.44     -0.5830;
    3259.66  0.6976 -1287.0971   -4100.81     -4.1349;
    2751.76  0.8263  -706.2933   -2441.60     -2.6569;
    2483.84  0.9155  -339.8320   -1374.14     -1.7414;
    491.64   0.8926  -512.7661   -1676.75     -1.2304;
    3525.82  0.4978 -3623.4371  -11748.81    -10.6481;
    2820.63  0.6223 -2363.0848   -7785.79     -6.7525;
    2363.49  0.7427 -1472.5881   -5068.77     -4.4211
]

@testset "Supplied public states" begin
    cases = Tuple[]
    for (i, T) in ((1, 298.15), (2, 298.15), (3, 423.15), (4, 548.15))
        for P in (1e6, 1e7)
            push!(cases, (T, P, [1.0], [i], zeros(1, 1)))
        end
    end
    for (ids, T, interaction) in (([1, 2], 298.15, 0.03),
                                  ([2, 3], 423.15, 0.0),
                                  ([3, 4], 548.15, 0.0))
        k = [0.0 interaction; interaction 0.0]
        push!(cases, (T, 2e6, [0.5, 0.5], ids, k))
        for x1 in (0.25, 0.5, 0.75)
            push!(cases, (T, 8e6, [x1, 1.0 - x1], ids, k))
        end
    end
    for (row, (T, P, x, ids, k)) in enumerate(cases)
        q = evaluate_state(T, P, x, MM[ids], SS[ids], EE[ids], MW[ids], k, "stable")
        @test q.converged
        @test isapprox(q.rho_mol_m3, PUBLIC_VALUES[row, 1]; rtol=5e-4, atol=0.03)
        @test isapprox(q.Z, PUBLIC_VALUES[row, 2]; rtol=4e-4, atol=8e-5)
        @test isapprox(q.Ares_J_mol, PUBLIC_VALUES[row, 3]; rtol=8e-4, atol=0.06)
        @test isapprox(q.Hres_J_mol, PUBLIC_VALUES[row, 4]; rtol=1e-3, atol=0.2)
        @test isapprox(q.Sres_J_mol_K, PUBLIC_VALUES[row, 5]; rtol=2e-3, atol=0.003)
        @test isapprox(q.Hres_J_mol - T * q.Sres_TP_J_mol_K,
                       q.Gres_TP_J_mol; rtol=1e-11, atol=1e-9)
        @test isapprox(sum(x .* q.lnphi) * R * T,
                       q.Gres_TP_J_mol; rtol=1e-11, atol=1e-9)
        fixed = evaluate_pressure(T, q.rho_mol_m3, x, MM[ids], SS[ids], EE[ids], k)
        @test isapprox(fixed.P_Pa, P; rtol=3e-9, atol=1e-5)
    end
end

@testset "Parameterized thermodynamic identities" begin
    T, rho = 320.0, 2000.0
    x = [0.3, 0.7]
    m, s, e = [1.13, 2.77], [3.5, 3.9], [120.0, 240.0]
    mass = [20.0, 70.0]
    k = [0.0 0.04; 0.04 0.0]
    q = evaluate_pressure(T, rho, x, m, s, e, k)
    h = 0.02
    ap = evaluate_pressure(T, rho + h, x, m, s, e, k).Ares_J_mol / (R * T)
    am = evaluate_pressure(T, rho - h, x, m, s, e, k).Ares_J_mol / (R * T)
    @test isapprox(q.Z, 1.0 + rho * (ap - am) / (2h); rtol=2e-7, atol=2e-8)
    zero_state = evaluate_pressure(T, 0.0, x, m, s, e, k)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_pressure(T, 1e-5, x, m, s, e, k)
    @test abs(dilute.Z - 1.0) < 1e-7
    reversed = evaluate_pressure(T, rho, reverse(x), reverse(m),
                                 reverse(s), reverse(e), k[[2, 1], [2, 1]])
    @test isapprox(q.P_Pa, reversed.P_Pa; rtol=1e-12)
    pure = evaluate_pressure(T, rho, [1.0], m[1:1], s[1:1], e[1:1], zeros(1, 1))
    endpoint = evaluate_pressure(T, rho, [1.0, 0.0], m, s, e, k)
    @test isapprox(pure.P_Pa, endpoint.P_Pa; rtol=1e-12)
    @test_throws ArgumentError evaluate_pressure(-T, rho, x, m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(T, -rho, x, m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.2, 0.2], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, s, e, [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, s, e, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(T, 1e5, x, m, s, e, mass, k, "unknown")
end

@testset "Binary coexistence and pure limit" begin
    ids = [3, 4]
    T, x = 320.0, [0.5, 0.5]
    m, s, e, mass = MM[ids], SS[ids], EE[ids], MW[ids]
    k = zeros(2, 2)
    b = bubble_point(T, x, m, s, e, mass, k)
    @test b.converged
    if b.converged
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        l = evaluate_state(T, b.P_Pa, x, m, s, e, mass, k, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, s, e, mass, k, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi)) < 2e-6
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=3e-6)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=3e-6)
    end
    ids = [2, 3]
    pure = bubble_point(150.0, [1.0, 0.0], MM[ids], SS[ids], EE[ids], MW[ids], k)
    @test pure.converged
    if pure.converged
        @test pure.y_vapor == [1.0, 0.0]
        @test pure.rho_liquid_mol_m3 > pure.rho_vapor_mol_m3
    end
end