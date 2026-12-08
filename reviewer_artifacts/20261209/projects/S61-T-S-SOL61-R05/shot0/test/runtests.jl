using Test
using TitanPCSAFT

const PARAMETERS = (
    (m = 1.2414, s = 3.2992, e = 89.223, M = 28.0134),
    (m = 1.0, s = 3.7039, e = 150.030, M = 16.0425),
    (m = 2.0020, s = 3.6184, e = 208.110, M = 44.0956),
    (m = 3.0576, s = 3.7983, e = 236.770, M = 86.1754)
)

# Rounded frozen public values, used only by tests.
# Entries: component indices, T(K), P(Pa), x1, kij, rho, Z, A, H, S.
const PUBLIC = [
    ((1,), 298.15, 1e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1,2), 298.15, 2e6, 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1,2), 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1,2), 298.15, 8e6, 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1,2), 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2,3), 423.15, 2e6, 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2,3), 423.15, 8e6, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2,3), 423.15, 8e6, 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2,3), 423.15, 8e6, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3,4), 548.15, 2e6, 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3,4), 548.15, 8e6, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3,4), 548.15, 8e6, 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3,4), 548.15, 8e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

function case_inputs(indices, x1, interaction)
    components = [PARAMETERS[i] for i in indices]
    x = length(indices) == 1 ? [1.0] : [x1, 1.0 - x1]
    m = [p.m for p in components]
    s = [p.s for p in components]
    e = [p.e for p in components]
    M = [p.M for p in components]
    k = zeros(length(indices), length(indices))
    if length(indices) == 2
        k[1,2] = k[2,1] = interaction
    end
    return x, m, s, e, M, k
end

@testset "Frozen public states" begin
    for (number, row) in enumerate(PUBLIC)
        indices, T, P, x1, interaction, rho, Z, A, H, S = row
        x, m, s, e, M, k = case_inputs(indices, x1, interaction)
        result = evaluate_state(T, P, x, m, s, e, M, k, "stable")
        @test result.converged
        @test isapprox(result.rho_mol_m3, rho; rtol = 3e-4, atol = 0.03)
        @test isapprox(result.Z, Z; rtol = 2e-4, atol = 8e-5)
        @test isapprox(result.Ares_J_mol, A; rtol = 8e-4, atol = 0.05)
        @test isapprox(result.Hres_J_mol, H; rtol = 8e-4, atol = 0.5)
        @test isapprox(result.Sres_J_mol_K, S; rtol = 8e-4, atol = 0.006)

        fixed = evaluate_pressure(T, result.rho_mol_m3, x, m, s, e, k)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol = 2e-8, atol = 2e-6)

        @test isapprox(result.Hres_J_mol,
                       result.Ares_J_mol + T * result.Sres_J_mol_K +
                       R * T * (result.Z - 1.0);
                       rtol = 2e-12, atol = 2e-9)
        gibbs = result.Hres_J_mol - T * result.Sres_PT_J_mol_K
        @test isapprox(gibbs, R * T * sum(x .* result.lnphi);
                       rtol = 2e-11, atol = 2e-8)
    end
end

@testset "Helmholtz density derivative and dilute limit" begin
    x, m, s, e, M, k = case_inputs((1,2), 0.35, 0.03)
    T = 310.0
    rho = 2200.0
    h = rho * 2e-5
    base = evaluate_pressure(T, rho, x, m, s, e, k)
    plus = evaluate_pressure(T, rho + h, x, m, s, e, k)
    minus = evaluate_pressure(T, rho - h, x, m, s, e, k)
    derivative_Z = 1.0 + rho * (plus.Ares_J_mol - minus.Ares_J_mol) /
                          (2h * R * T)
    @test isapprox(base.Z, derivative_Z; rtol = 2e-8, atol = 2e-9)

    gas = evaluate_pressure(T, 1e-6, x, m, s, e, k)
    @test isapprox(gas.Z, 1.0; atol = 1e-7)
    @test abs(gas.Ares_J_mol) < 1e-4
end

@testset "Input rejection" begin
    x, m, s, e, M, k = case_inputs((1,2), 0.2, 0.03)
    @test_throws ArgumentError evaluate_state(0.0, 1e5, x, m, s, e, M, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, x, m, s, e, M, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.2,0.7], m, s, e, M, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [-0.1,1.1], m, s, e, M, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, s, e, M, k, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 0.0, x, m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, m[1:1], s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, m, s, e, [0.0 0.03; 0.02 0.0])
end

@testset "Titan binary branches and bubble fugacities" begin
    x, m, s, e, M, k = case_inputs((1,2), 0.2, 0.03)
    liquid = evaluate_state(90.0, 150000.0, x, m, s, e, M, k, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, s, e, M, k, "vapor")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3

    bubble = bubble_point(110.0, x, m, s, e, M, k)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol = 1e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        sl = evaluate_state(110.0, bubble.P_Pa, x, m, s, e, M, k, "liquid")
        sv = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                            m, s, e, M, k, "vapor")
        @test maximum(abs.(log.(x) .+ sl.lnphi .-
                           log.(bubble.y_vapor) .- sv.lnphi)) < 1e-6
    end
end