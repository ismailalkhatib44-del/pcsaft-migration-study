using Test
using PCSAFT

const M = [1.2414, 1.0, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSILON = [89.223, 150.030, 208.110, 236.770]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

# Public observations are validation data only. Source never reads these.
# Columns: rho, Z, Ares, Hres, Sres (fixed-density entropy reference).
const EXPECTED = [
    404.64   0.9969   -7.9182     -68.22     -0.1768;
    4062.73  0.9929   -50.5755    -608.18    -1.8113;
    411.07   0.9813   -46.8815    -163.74    -0.2367;
    4815.90  0.8376   -478.8895   -1693.05   -2.7223;
    301.06   0.9441   -199.8159   -615.21    -0.5170;
    5864.61  0.4847   -2836.5004  -8681.56   -9.5284;
    243.31   0.9018   -462.6493   -1444.48   -0.9745;
    4475.52  0.4903   -5208.2323  -17111.90  -17.4778;
    822.09   0.9814   -47.8709    -216.35    -0.4103;
    3561.67  0.9061   -269.2326   -1067.81   -1.8976;
    3431.49  0.9405   -177.2957   -837.18    -1.7182;
    3333.73  0.9680   -103.8937   -651.16    -1.5698;
    596.37   0.9532   -169.1060   -580.44    -0.5830;
    3259.66  0.6976   -1287.0971  -4100.81   -4.1349;
    2751.76  0.8263   -706.2933   -2441.60   -2.6569;
    2483.84  0.9155   -339.8320   -1374.14   -1.7414;
    491.64   0.8926   -512.7661   -1676.75   -1.2304;
    3525.82  0.4978   -3623.4371  -11748.81  -10.6481;
    2820.63  0.6223   -2363.0848  -7785.79   -6.7525;
    2363.49  0.7427   -1472.5881  -5068.77   -4.4211
]

function check_public(row, T, P, ids, x, kij)
    state = evaluate_state(T, P, x, M[ids], SIGMA[ids], EPSILON[ids],
                           MASS[ids], kij, "stable")
    @test state.converged
    @test isapprox(state.rho_mol_m3, EXPECTED[row, 1]; rtol=6e-4, atol=0.02)
    @test isapprox(state.Z, EXPECTED[row, 2]; rtol=6e-4, atol=6e-5)
    @test isapprox(state.Ares_J_mol, EXPECTED[row, 3]; rtol=8e-4, atol=0.02)
    @test isapprox(state.Hres_J_mol, EXPECTED[row, 4]; rtol=8e-4, atol=0.04)
    @test isapprox(state.Sres_J_mol_K, EXPECTED[row, 5]; rtol=3e-3, atol=8e-4)
    fixed = evaluate_pressure(T, state.rho_mol_m3, x, M[ids],
                              SIGMA[ids], EPSILON[ids], kij)
    @test fixed.converged
    @test isapprox(fixed.P_Pa, P; rtol=2e-8)
    @test isapprox(state.Hres_J_mol - T * state.Sres_TP_J_mol_K,
                   state.Gres_TP_J_mol; rtol=1e-11, atol=1e-8)
    @test isapprox(R * T * sum(x .* state.lnphi), state.Gres_TP_J_mol;
                   rtol=1e-10, atol=1e-8)
end

@testset "Twenty public states" begin
    row = 0
    for (i, T) in enumerate((298.15, 298.15, 423.15, 548.15))
        for P in (1e6, 1e7)
            row += 1
            check_public(row, T, P, [i], [1.0], zeros(1, 1))
        end
    end
    for (ids, T, interaction) in (([1, 2], 298.15, 0.03),
                                   ([2, 3], 423.15, 0.0),
                                   ([3, 4], 548.15, 0.0))
        kij = [0.0 interaction; interaction 0.0]
        for (P, x1) in ((2e6, 0.5), (8e6, 0.25), (8e6, 0.5), (8e6, 0.75))
            row += 1
            check_public(row, T, P, ids, [x1, 1.0 - x1], kij)
        end
    end
end

@testset "Limits and derivatives" begin
    x = [0.37, 0.63]
    ids = [2, 3]
    kij = [0.0 0.02; 0.02 0.0]
    zero_state = evaluate_pressure(300.0, 0.0, x, M[ids],
                                   SIGMA[ids], EPSILON[ids], kij)
    @test zero_state.converged
    @test zero_state.Z == 1.0
    @test zero_state.P_Pa == 0.0
    @test zero_state.Ares_J_mol == 0.0

    T, rho = 325.0, 1600.0
    delta = rho * 1e-5
    aplus = evaluate_pressure(T, rho + delta, x, M[ids],
                              SIGMA[ids], EPSILON[ids], kij).Ares_J_mol / (R * T)
    aminus = evaluate_pressure(T, rho - delta, x, M[ids],
                               SIGMA[ids], EPSILON[ids], kij).Ares_J_mol / (R * T)
    center = evaluate_pressure(T, rho, x, M[ids], SIGMA[ids], EPSILON[ids], kij)
    @test isapprox(center.Z - 1.0, rho * (aplus - aminus) / (2delta);
                   rtol=1e-7, atol=1e-9)

    state = evaluate_state(350.0, 2e6, x, M[ids], SIGMA[ids],
                           EPSILON[ids], MASS[ids], kij, "stable")
    reverse_state = evaluate_state(350.0, 2e6, reverse(x), reverse(M[ids]),
                                   reverse(SIGMA[ids]), reverse(EPSILON[ids]),
                                   reverse(MASS[ids]), kij, "stable")
    @test state.converged && reverse_state.converged
    @test isapprox(state.rho_mol_m3, reverse_state.rho_mol_m3; rtol=1e-10)
    @test isapprox(state.lnphi, reverse(reverse_state.lnphi); rtol=1e-9, atol=1e-10)

    # Carnahan-Starling limit: m=1, epsilon=0, effective d=0.88*sigma.
    hard = evaluate_pressure(300.0, 5000.0, [1.0], [1.0], [3.5], [0.0], zeros(1, 1))
    eta = pi / 6 * 5000.0 * N_A * 1e-30 * (0.88 * 3.5)^3
    @test isapprox(hard.Z, (1 + eta + eta^2 - eta^3) / (1 - eta)^3; rtol=1e-13)
end

function check_bubble(T, x, ids)
    kij = zeros(2, 2)
    b = bubble_point(T, x, M[ids], SIGMA[ids], EPSILON[ids], MASS[ids], kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        liquid = evaluate_state(T, b.P_Pa, x, M[ids], SIGMA[ids],
                                EPSILON[ids], MASS[ids], kij, "liquid")
        vapor = evaluate_state(T, b.P_Pa, b.y_vapor, M[ids], SIGMA[ids],
                               EPSILON[ids], MASS[ids], kij, "vapor")
        @test liquid.converged && vapor.converged
        @test isapprox(liquid.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(vapor.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
        for i in eachindex(x)
            if x[i] > 0
                @test abs(log(x[i]) + liquid.lnphi[i] -
                          log(b.y_vapor[i]) - vapor.lnphi[i]) < 1e-7
            else
                @test b.y_vapor[i] == 0.0
            end
        end
    end
end

@testset "Coexistence" begin
    check_bubble(150.0, [1.0, 0.0], [2, 3])
    check_bubble(330.0, [0.4, 0.6], [3, 4])
end

@testset "Input validation" begin
    args = ([1.0], [1.0], [3.7039], [150.03], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(-1.0, 100.0, args...)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, args...)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5],
                                                 [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5, 0.5],
                                                 [1.0, 2.0], [3.7, 3.6],
                                                 [150.0, 208.0], [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], [1.0],
                                              [3.7], [150.0], [16.0],
                                              zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], [1.0],
                                              [3.7], [150.0], [16.0],
                                              zeros(1, 1), "unknown")
end