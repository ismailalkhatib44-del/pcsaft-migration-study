using Test
using PCSAFT

# Explicit fixtures supplied in the frozen material; used only in tests.
const PARAMS = [
    (m = 1.2414, sigma = 3.2992, epsilon = 89.223, M = 28.0134),
    (m = 1.0000, sigma = 3.7039, epsilon = 150.030, M = 16.0425),
    (m = 2.0020, sigma = 3.6184, epsilon = 208.110, M = 44.0956),
    (m = 3.0576, sigma = 3.7983, epsilon = 236.770, M = 86.1754)
]

# Columns: component indices, T, P, first mole fraction, kij,
# molar density, total Z, Ares, Hres, Sres at fixed T and density.
const PUBLIC = [
    ((1,), 298.15, 1e6, 1.00, 0.000, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1e7, 1.00, 0.000, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1e6, 1.00, 0.000, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1e7, 1.00, 0.000, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1e6, 1.00, 0.000, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1e7, 1.00, 0.000, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1e6, 1.00, 0.000, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1e7, 1.00, 0.000, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1,2), 298.15, 2e6, 0.50, 0.030, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1,2), 298.15, 8e6, 0.25, 0.030, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1,2), 298.15, 8e6, 0.50, 0.030, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1,2), 298.15, 8e6, 0.75, 0.030, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2,3), 423.15, 2e6, 0.50, 0.000, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2,3), 423.15, 8e6, 0.25, 0.000, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2,3), 423.15, 8e6, 0.50, 0.000, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2,3), 423.15, 8e6, 0.75, 0.000, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3,4), 548.15, 2e6, 0.50, 0.000, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3,4), 548.15, 8e6, 0.25, 0.000, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3,4), 548.15, 8e6, 0.50, 0.000, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3,4), 548.15, 8e6, 0.75, 0.000, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

function fixture(indices, x1, interaction)
    rows = [PARAMS[i] for i in indices]
    n = length(rows)
    x = n == 1 ? [1.0] : [x1, 1.0 - x1]
    k = zeros(n, n)
    if n == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return x, [v.m for v in rows], [v.sigma for v in rows],
           [v.epsilon for v in rows], [v.M for v in rows], k
end

@testset "Supplied public states" begin
    for row in PUBLIC
        ids, T, P, x1, interaction, rho, Z, A, H, S = row
        x, m, sigma, epsilon, masses, k = fixture(ids, x1, interaction)
        state = evaluate_state(T, P, x, m, sigma, epsilon, masses, k, "stable")
        @test state.converged
        if state.converged
            # References have rounded densities, Z, and departure properties.
            @test isapprox(state.rho_mol_m3, rho; rtol = 0.003, atol = 0.02)
            @test isapprox(state.Z, Z; rtol = 0.003, atol = 0.0001)
            @test isapprox(state.Ares_J_mol, A; rtol = 0.004, atol = 0.03)
            @test isapprox(state.Hres_J_mol, H; rtol = 0.004, atol = 0.5)
            @test isapprox(state.Sres_J_mol_K, S; rtol = 0.005, atol = 0.003)

            fixed = evaluate_pressure(T, state.rho_mol_m3,
                                      x, m, sigma, epsilon, k)
            @test fixed.converged
            @test isapprox(fixed.P_Pa, P; rtol = 1e-8, atol = 1e-5)
            @test isapprox(state.Hres_J_mol,
                           state.Ares_J_mol + T * state.Sres_J_mol_K +
                           R * T * (state.Z - 1.0); rtol = 1e-11, atol = 1e-9)
            @test isapprox(R * T * sum(x .* state.lnphi),
                           state.Gres_J_mol; rtol = 1e-11, atol = 1e-9)
            @test isapprox(state.Sres_TP_J_mol_K,
                           state.Sres_J_mol_K + R * log(state.Z);
                           rtol = 1e-12, atol = 1e-12)
        end
    end
end

@testset "Dilute limit and input validation" begin
    x, m, s, e, masses, k = fixture((2,), 1.0, 0.0)
    zero_density = evaluate_pressure(300.0, 0.0, x, m, s, e, k)
    @test zero_density.converged
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0
    dilute = evaluate_pressure(300.0, 1e-5, x, m, s, e, k)
    @test isapprox(dilute.Z, 1.0; atol = 1e-8)
    @test_throws ArgumentError evaluate_pressure(-1.0, 100.0, x, m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.8], m, s, e, k)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, s, e,
                                             masses, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, s, e,
                                             masses, k, "unknown")
    @test_throws DomainError evaluate_pressure(300.0, 1e8, x, m, s, e, k)
end

@testset "Phase branches and bubble equilibrium" begin
    x, m, s, e, masses, k = fixture((2,), 1.0, 0.0)
    vapor = evaluate_state(150.0, 1e5, x, m, s, e, masses, k, "vapor")
    liquid = evaluate_state(150.0, 1e5, x, m, s, e, masses, k, "liquid")
    @test vapor.converged && liquid.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3

    x, m, s, e, masses, k = fixture((2,3), 1.0, 0.0)
    pure = bubble_point(150.0, x, m, s, e, masses, k)
    @test pure.converged
    if pure.converged
        l = evaluate_state(150.0, pure.P_Pa, x, m, s, e, masses, k, "liquid")
        v = evaluate_state(150.0, pure.P_Pa, x, m, s, e, masses, k, "vapor")
        @test abs(l.lnphi[1] - v.lnphi[1]) < 1e-6
        @test pure.y_vapor == x
    end

    x, m, s, e, masses, k = fixture((2,3), 0.25, 0.0)
    bubble = bubble_point(230.0, x, m, s, e, masses, k)
    @test bubble.converged
    if bubble.converged
        y = bubble.y_vapor
        @test isapprox(sum(y), 1.0; atol = 1e-14)
        @test all(v -> v > 0.0, y)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(230.0, bubble.P_Pa, x, m, s, e, masses, k, "liquid")
        v = evaluate_state(230.0, bubble.P_Pa, y, m, s, e, masses, k, "vapor")
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(y) .- v.lnphi)) < 1e-6
    end
end