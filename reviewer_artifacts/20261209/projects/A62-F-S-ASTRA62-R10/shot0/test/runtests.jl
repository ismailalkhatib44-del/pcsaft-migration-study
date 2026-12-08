using Test
using PCSAFT

const GAS_R = 8.31446261815324
const M = [1.2414, 1.0000, 2.0020, 3.0576]
const SIG = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSILON = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

# Rounded public observations are used exclusively as regression tests.
# Columns are component indices, T, P in bar, x1, kij, rho, Z, A, H, S.
const OBSERVATIONS = (
    (1, 0, 298.15, 10, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 100, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 10, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 100, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 10, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 100, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 10, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 100, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 20, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 80, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 80, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 80, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 20, 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 80, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 80, 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 80, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 20, 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 80, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 80, 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 80, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
)

@testset "Public state observations and closure" begin
    for (i, j, T, bar, x1, k, rho, z, a, h, s) in OBSERVATIONS
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        K = j == 0 ? zeros(1, 1) : [0.0 k; k 0.0]
        P = bar * 1.0e5
        state = evaluate_state(T, P, x, M[ids], SIG[ids], EPSILON[ids],
                               MW[ids], K, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho, rtol=5.0e-4, atol=0.015)
        @test isapprox(state.Z, z, rtol=5.0e-4, atol=0.0001)
        @test isapprox(state.Ares_J_mol, a, rtol=0.001, atol=0.03)
        @test isapprox(state.Hres_J_mol, h, rtol=0.001, atol=0.1)
        @test isapprox(state.Sres_J_mol_K, s, rtol=0.001, atol=0.0005)
        fixed = evaluate_pressure(T, state.rho_mol_m3, x, M[ids],
                                  SIG[ids], EPSILON[ids], K)
        @test isapprox(fixed.P_Pa, P, rtol=1.0e-9)
        @test isapprox(fixed.Ares_J_mol, state.Ares_J_mol, rtol=1.0e-10)
        @test isapprox(state.Hres_J_mol - T * state.Sres_J_mol_K,
                       state.Ares_J_mol + GAS_R * T * (state.Z - 1.0),
                       rtol=1.0e-10, atol=1.0e-8)
        @test isapprox(sum(x .* state.lnphi),
                       state.Ares_J_mol / (GAS_R * T) +
                       state.Z - 1.0 - log(state.Z), atol=1.0e-11)
    end
end

@testset "Limits, pressure derivative and component symmetry" begin
    ids = [1, 2]
    x = [0.31, 0.69]
    K = [0.0 0.03; 0.03 0.0]
    args = (x, M[ids], SIG[ids], EPSILON[ids], K)
    T = 280.0
    ideal = evaluate_pressure(T, 0.0, args...)
    @test ideal.P_Pa == 0.0
    @test ideal.Z == 1.0
    @test ideal.Ares_J_mol == 0.0

    rho = 3300.0
    dh = rho * 1.0e-5
    f = evaluate_pressure(T, rho, args...)
    fp = evaluate_pressure(T, rho + dh, args...)
    fm = evaluate_pressure(T, rho - dh, args...)
    zfd = 1.0 + rho * (fp.Ares_J_mol - fm.Ares_J_mol) /
          (2.0 * dh * GAS_R * T)
    @test isapprox(f.Z, zfd, atol=2.0e-8)

    a = evaluate_state(T, 5.0e6, x, M[ids], SIG[ids], EPSILON[ids],
                       MW[ids], K, "stable")
    rev = reverse(ids)
    b = evaluate_state(T, 5.0e6, reverse(x), M[rev], SIG[rev],
                       EPSILON[rev], MW[rev], K, "stable")
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3, rtol=1.0e-10)
    @test isapprox(a.lnphi, reverse(b.lnphi), atol=1.0e-10)
end

@testset "Binary equilibrium and pure endpoint" begin
    ids = [3, 4]
    K = zeros(2, 2)
    args = (M[ids], SIG[ids], EPSILON[ids], MW[ids], K)
    x = [0.4, 0.6]
    T = 320.0
    bubble = bubble_point(T, x, args...)
    @test bubble.converged
    if bubble.converged
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3 > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0, atol=1.0e-13)
        @test bubble.y_vapor[1] > x[1]
        l = evaluate_state(T, bubble.P_Pa, x, args..., "liquid")
        v = evaluate_state(T, bubble.P_Pa, bubble.y_vapor, args..., "vapor")
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                          log.(bubble.y_vapor) .- v.lnphi)) < 1.0e-7
        @test isapprox(l.rho_mol_m3, bubble.rho_liquid_mol_m3, rtol=1.0e-7)
        @test isapprox(v.rho_mol_m3, bubble.rho_vapor_mol_m3, rtol=1.0e-7)
    end
    pure = bubble_point(T, [1.0, 0.0], args...)
    @test pure.converged
    if pure.converged
        @test pure.y_vapor == [1.0, 0.0]
        @test pure.rho_liquid_mol_m3 > pure.rho_vapor_mol_m3
    end
end

@testset "Invalid inputs" begin
    K = zeros(1, 1)
    args = ([1.0], [1.0], [3.7], [150.0], K)
    @test_throws ArgumentError evaluate_pressure(-1.0, 100.0, args...)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, args...)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.8],
                                                 [1.0], [3.7], [150.0], K)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 100.0, [1.0],
                                                     [1.0, 2.0], [3.7], [150.0], K)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], [1.0],
                                              [3.7], [150.0], [16.0], K, "stable")
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5, 0.5],
                                                 M[1:2], SIG[1:2], EPSILON[1:2],
                                                 [0.0 0.02; 0.03 0.0])
end