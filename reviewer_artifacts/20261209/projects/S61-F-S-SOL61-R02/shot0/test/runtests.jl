using Test
using PCSAFT

# Explicit public parameters, used only in tests.
const COMPONENTS = [
    28.0134  1.2414  3.2992  89.223
    16.0425  1.0000  3.7039  150.030
    44.0956  2.0020  3.6184  208.110
    86.1754  3.0576  3.7983  236.770
]

# rho, full Z, Ares, Hres, Sres(T,rho); supplied rounded reference.
const EXPECTED = [
    404.64   0.9969  -7.9182     -68.22     -0.1768
    4062.73  0.9929  -50.5755    -608.18    -1.8113
    411.07   0.9813  -46.8815    -163.74    -0.2367
    4815.90  0.8376  -478.8895   -1693.05   -2.7223
    301.06   0.9441  -199.8159   -615.21    -0.5170
    5864.61  0.4847  -2836.5004  -8681.56   -9.5284
    243.31   0.9018  -462.6493   -1444.48   -0.9745
    4475.52  0.4903  -5208.2323  -17111.90  -17.4778
    822.09   0.9814  -47.8709    -216.35    -0.4103
    3561.67  0.9061  -269.2326   -1067.81   -1.8976
    3431.49  0.9405  -177.2957   -837.18    -1.7182
    3333.73  0.9680  -103.8937   -651.16    -1.5698
    596.37   0.9532  -169.1060   -580.44    -0.5830
    3259.66  0.6976  -1287.0971  -4100.81   -4.1349
    2751.76  0.8263  -706.2933   -2441.60   -2.6569
    2483.84  0.9155  -339.8320   -1374.14   -1.7414
    491.64   0.8926  -512.7661   -1676.75   -1.2304
    3525.82  0.4978  -3623.4371  -11748.81  -10.6481
    2820.63  0.6223  -2363.0848  -7785.79   -6.7525
    2363.49  0.7427  -1472.5881  -5068.77   -4.4211
]

function public_case(i)
    if i <= 8
        component = div(i + 1, 2)
        ids = [component]
        T = component <= 2 ? 298.15 : component == 3 ? 423.15 : 548.15
        P = isodd(i) ? 1.0e6 : 1.0e7
        x = [1.0]
        k = zeros(1, 1)
    else
        block = div(i - 9, 4)
        ids = block == 0 ? [1, 2] : block == 1 ? [2, 3] : [3, 4]
        T = block == 0 ? 298.15 : block == 1 ? 423.15 : 548.15
        within = mod(i - 9, 4)
        P = within == 0 ? 2.0e6 : 8.0e6
        x1 = within == 0 ? 0.5 : within == 1 ? 0.25 : within == 2 ? 0.5 : 0.75
        x = [x1, 1 - x1]
        interaction = block == 0 ? 0.030 : 0.0
        k = [0.0 interaction; interaction 0.0]
    end
    rows = COMPONENTS[ids, :]
    return T, P, x, rows[:, 2], rows[:, 3], rows[:, 4], rows[:, 1], k
end

@testset "Supplied public states and thermodynamic consistency" begin
    for i in 1:20
        T, P, x, m, s, e, mass, k = public_case(i)
        r = evaluate_state(T, P, x, m, s, e, mass, k, "stable")
        @test r.converged
        if r.converged
            @test isapprox(r.rho_mol_m3, EXPECTED[i, 1]; rtol=2.0e-3)
            @test isapprox(r.Z, EXPECTED[i, 2]; rtol=2.0e-3)
            @test isapprox(r.Ares_J_mol, EXPECTED[i, 3]; rtol=5.0e-3, atol=0.03)
            @test isapprox(r.Hres_J_mol, EXPECTED[i, 4]; rtol=5.0e-3, atol=0.1)
            @test isapprox(r.Sres_J_mol_K, EXPECTED[i, 5]; rtol=5.0e-3, atol=0.001)

            fixed = evaluate_pressure(T, r.rho_mol_m3, x, m, s, e, k)
            @test fixed.converged
            @test isapprox(fixed.P_Pa, P; rtol=2.0e-9)
            @test isapprox(fixed.Z, r.Z; rtol=2.0e-10)
            @test isapprox(fixed.Ares_J_mol, r.Ares_J_mol; rtol=2.0e-10)

            @test isapprox(r.Hres_J_mol - T * r.Sres_TP_J_mol_K,
                           r.Gres_J_mol; rtol=2.0e-11, atol=1.0e-8)
            @test isapprox(sum(x .* r.lnphi) * R * T,
                           r.Gres_J_mol; rtol=2.0e-11, atol=1.0e-8)
            @test isapprox(r.Sres_TP_J_mol_K - r.Sres_J_mol_K,
                           R * log(r.Z); atol=1.0e-11)
        end
    end
end

@testset "Independent density derivative and ideal limit" begin
    T, P, x, m, s, e, mass, k = public_case(11)
    r = evaluate_state(T, P, x, m, s, e, mass, k, "stable")
    @test r.converged
    if r.converged
        rho = r.rho_mol_m3
        h = rho * 2.0e-5
        plus = evaluate_pressure(T, rho + h, x, m, s, e, k)
        minus = evaluate_pressure(T, rho - h, x, m, s, e, k)
        derivative = (plus.Ares_J_mol - minus.Ares_J_mol) / (2h)
        @test isapprox(1 + rho * derivative / (R * T), r.Z; rtol=1.0e-7)
        permuted = evaluate_state(T, P, reverse(x), reverse(m), reverse(s),
                                  reverse(e), reverse(mass), k[[2, 1], [2, 1]],
                                  "stable")
        @test permuted.converged
        @test isapprox(permuted.rho_mol_m3, r.rho_mol_m3; rtol=1.0e-10)
        @test isapprox(permuted.Hres_J_mol, r.Hres_J_mol; rtol=1.0e-10)
        @test isapprox(reverse(permuted.lnphi), r.lnphi; rtol=1.0e-9)
    end
    vacuum = evaluate_pressure(T, 0.0, x, m, s, e, k)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0
    dilute = evaluate_pressure(T, 1.0e-5, x, m, s, e, k)
    @test isapprox(dilute.Z, 1.0; atol=1.0e-7)
    @test abs(dilute.Ares_J_mol) < 1.0e-3
end

@testset "Vapor-liquid calculations" begin
    ids = [3, 4]
    rows = COMPONENTS[ids, :]
    m, s, e, mass = rows[:, 2], rows[:, 3], rows[:, 4], rows[:, 1]
    k = zeros(2, 2)
    for x in ([1.0, 0.0], [0.5, 0.5])
        b = bubble_point(330.0, x, m, s, e, mass, k)
        @test b.converged
        if b.converged
            @test b.P_Pa > 0
            @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
            L = evaluate_state(330.0, b.P_Pa, x, m, s, e, mass, k, "liquid")
            V = evaluate_state(330.0, b.P_Pa, b.y_vapor, m, s, e, mass, k, "vapor")
            @test L.converged && V.converged
            if L.converged && V.converged
                @test isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3; rtol=5.0e-6)
                @test isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3; rtol=5.0e-6)
                for i in eachindex(x)
                    if x[i] > 0
                        mismatch = log(x[i]) + L.lnphi[i] -
                                   log(b.y_vapor[i]) - V.lnphi[i]
                        @test abs(mismatch) < 2.0e-6
                    end
                end
            end
        end
    end
end

@testset "Input validation" begin
    m, s, e, mass = [1.0], [3.7039], [150.03], [16.0425]
    k = zeros(1, 1)
    @test_throws ArgumentError evaluate_pressure(-1.0, 100.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [1.0], m, s, e, [0.1;;])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, s, e, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m, s, e, mass, k, "unknown")
    @test_throws DomainError evaluate_pressure(300.0, 1.0e8, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 2.0], [3.7, 3.6],
        [150.0, 208.0], [0.0 0.02; 0.03 0.0])
end