using Test
using TitanPCSAFT

const MASS = [28.0134, 16.0425, 44.0956, 86.1754]
const M = [1.2414, 1.0, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSILON = [89.223, 150.030, 208.110, 236.770]

# Frozen public reference rows are validation data only.
# Columns: component indices, T/K, P/Pa, x1, rho, Z, Ares, Hres, Sres.
const REFERENCES = [
    ([1], 298.15, 1e6, 1.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ([1], 298.15, 1e7, 1.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1e6, 1.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ([2], 298.15, 1e7, 1.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1e6, 1.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ([3], 423.15, 1e7, 1.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1e6, 1.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ([4], 548.15, 1e7, 1.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ([1, 2], 298.15, 2e6, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ([1, 2], 298.15, 8e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ([1, 2], 298.15, 8e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ([1, 2], 298.15, 8e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ([2, 3], 423.15, 2e6, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ([2, 3], 423.15, 8e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ([2, 3], 423.15, 8e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ([2, 3], 423.15, 8e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ([3, 4], 548.15, 2e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ([3, 4], 548.15, 8e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ([3, 4], 548.15, 8e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ([3, 4], 548.15, 8e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Frozen public reference states" begin
    for row in REFERENCES
        ids, T, P, x1, rho_ref, Z_ref, A_ref, H_ref, S_ref = row
        nc = length(ids)
        x = nc == 1 ? [1.0] : [x1, 1 - x1]
        kij = zeros(nc, nc)
        if ids == [1, 2]
            kij[1, 2] = kij[2, 1] = 0.03
        end
        state = evaluate_state(T, P, x, M[ids], SIGMA[ids],
                               EPSILON[ids], MASS[ids], kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho_ref; rtol=5e-4, atol=0.05)
        @test isapprox(state.Z, Z_ref; rtol=2e-4, atol=8e-5)
        @test isapprox(state.Ares_J_mol, A_ref; rtol=2e-3, atol=0.1)
        @test isapprox(state.Hres_J_mol, H_ref; rtol=2e-3, atol=0.5)
        @test isapprox(state.Sres_J_mol_K, S_ref; rtol=2e-3, atol=0.003)
        fixed = evaluate_pressure(T, state.rho_mol_m3, x,
                                  M[ids], SIGMA[ids], EPSILON[ids], kij)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=2e-8)
        @test isapprox(state.Hres_J_mol - T * state.Sres_J_mol_K,
                       state.Ares_J_mol + R * T * (state.Z - 1);
                       atol=1e-8, rtol=1e-12)
        @test isapprox(sum(x .* state.lnphi),
                       state.Ares_J_mol / (R * T) + state.Z - 1 - log(state.Z);
                       atol=1e-10)
    end
end

@testset "Parameterized equations and component permutation" begin
    T, rho = 310.0, 1300.0
    x = [0.37, 0.63]
    m = [1.32, 1.17]
    sigma = [3.41, 3.77]
    epsilon = [103.0, 161.0]
    mass = [24.0, 19.0]
    kij = [0.0 0.017; 0.017 0.0]
    fixed = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    state = evaluate_state(T, fixed.P_Pa, x, m, sigma, epsilon,
                           mass, kij, "stable")
    @test isapprox(state.rho_mol_m3, rho; rtol=1e-8)
    delta = rho * 1e-4
    plus = evaluate_pressure(T, rho + delta, x, m, sigma, epsilon, kij)
    minus = evaluate_pressure(T, rho - delta, x, m, sigma, epsilon, kij)
    derivative = (plus.Ares_J_mol - minus.Ares_J_mol) / (2 * delta)
    @test isapprox(fixed.Z, 1 + rho * derivative / (R * T); atol=1e-8)

    permuted = evaluate_state(T, fixed.P_Pa, reverse(x), reverse(m),
                             reverse(sigma), reverse(epsilon), reverse(mass),
                             kij[[2, 1], [2, 1]], "stable")
    @test isapprox(permuted.rho_mol_m3, state.rho_mol_m3; rtol=1e-10)
    @test isapprox(permuted.lnphi, reverse(state.lnphi); atol=1e-10)

    dilute = evaluate_pressure(T, 1e-6, x, m, sigma, epsilon, kij)
    @test isapprox(dilute.Z, 1.0; atol=1e-8)
    @test abs(dilute.Ares_J_mol) < 1e-5
end

@testset "Titan binary coexistence" begin
    x = [0.2, 0.8]
    kij = [0.0 0.03; 0.03 0.0]
    bubble = bubble_point(110.0, x, M[1:2], SIGMA[1:2],
                          EPSILON[1:2], MASS[1:2], kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(110.0, bubble.P_Pa, x, M[1:2], SIGMA[1:2],
                                EPSILON[1:2], MASS[1:2], kij, "liquid")
        vapor = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                               M[1:2], SIGMA[1:2], EPSILON[1:2],
                               MASS[1:2], kij, "vapor")
        @test isapprox(log.(x) .+ liquid.lnphi,
                       log.(bubble.y_vapor) .+ vapor.lnphi; atol=2e-6)
        pL = evaluate_pressure(110.0, bubble.rho_liquid_mol_m3, x,
                               M[1:2], SIGMA[1:2], EPSILON[1:2], kij)
        pV = evaluate_pressure(110.0, bubble.rho_vapor_mol_m3, bubble.y_vapor,
                               M[1:2], SIGMA[1:2], EPSILON[1:2], kij)
        @test isapprox(pL.P_Pa, pV.P_Pa; rtol=2e-7)
    end
end

@testset "Clear invalid-input errors" begin
    @test_throws ArgumentError evaluate_pressure(
        0.0, 100.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.3, 0.3], M[1:2], SIGMA[1:2],
        EPSILON[1:2], zeros(2, 2))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], M[1:2], SIGMA[1:2],
        EPSILON[1:2], [0.0 0.03; 0.02 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], [1.0], [3.7], [150.0],
        [16.0], zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], [1.0], [3.7], [150.0],
        [16.0], zeros(1, 1), "unknown")
end