using Test
using TitanPCSAFT

const COMPONENTS = (
    (M=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (M=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    (M=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    (M=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770),
)

# Public validation rows only. These data are not read by the implementation.
# Fields: component indices, T/K, P/Pa, x1, kij, density, Z, Ares, Hres, Sres.
const PUBLIC_STATES = (
    ((1,), 298.15, 1.0e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1.0e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1.0e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1.0e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1.0e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1.0e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1.0e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1.0e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1, 2), 298.15, 2.0e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1, 2), 298.15, 8.0e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1, 2), 298.15, 8.0e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1, 2), 298.15, 8.0e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2, 3), 423.15, 2.0e6, 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2, 3), 423.15, 8.0e6, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2, 3), 423.15, 8.0e6, 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2, 3), 423.15, 8.0e6, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3, 4), 548.15, 2.0e6, 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3, 4), 548.15, 8.0e6, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3, 4), 548.15, 8.0e6, 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3, 4), 548.15, 8.0e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
)

function parameters(indices, x1, interaction)
    components = [COMPONENTS[i] for i in indices]
    n = length(components)
    x = n == 1 ? [1.0] : [x1, 1.0 - x1]
    m = [c.m for c in components]
    sigma = [c.sigma for c in components]
    epsilon = [c.epsilon for c in components]
    masses = [c.M for c in components]
    kij = n == 1 ? zeros(1, 1) : [0.0 interaction; interaction 0.0]
    return x, m, sigma, epsilon, masses, kij
end

@testset "Supplied public states and thermodynamic identities" begin
    for row in PUBLIC_STATES
        indices, T, P, x1, interaction, rho_ref, Z_ref, A_ref, H_ref, S_ref = row
        x, m, sigma, epsilon, masses, kij = parameters(indices, x1, interaction)
        state = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho_ref; rtol=3.0e-4, atol=0.02)
        @test isapprox(state.Z, Z_ref; atol=1.5e-4)
        @test isapprox(state.Ares_J_mol, A_ref; rtol=5.0e-4, atol=0.03)
        @test isapprox(state.Hres_J_mol, H_ref; rtol=8.0e-4, atol=0.1)
        @test isapprox(state.Sres_J_mol_K, S_ref; rtol=1.0e-3, atol=0.003)

        pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test pressure.converged
        @test isapprox(pressure.P_Pa, P; rtol=1.0e-8)
        @test isapprox(pressure.Ares_J_mol, state.Ares_J_mol; rtol=1.0e-12)

        @test isapprox(
            state.Hres_J_mol,
            state.Ares_J_mol + T * state.Sres_J_mol_K +
            R * T * (state.Z - 1.0);
            rtol=2.0e-12, atol=1.0e-9,
        )
        @test isapprox(
            R * T * sum(x .* state.lnphi),
            state.Ares_J_mol + R * T * (state.Z - 1.0 - log(state.Z));
            rtol=2.0e-11, atol=1.0e-9,
        )
        @test isapprox(
            state.rho_mass_kg_m3,
            state.rho_mol_m3 * sum(x .* masses) * 1.0e-3;
            rtol=1.0e-12,
        )
    end
end

@testset "Derivatives, permutation, and zero-density limit" begin
    x, m, sigma, epsilon, masses, kij = parameters((1, 2), 0.3, 0.03)
    T = 298.15
    rho = 3200.0
    central = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    drho = rho * 1.0e-5
    low = evaluate_pressure(T, rho - drho, x, m, sigma, epsilon, kij)
    high = evaluate_pressure(T, rho + drho, x, m, sigma, epsilon, kij)
    Z_from_A = 1.0 + rho / (R * T) *
               (high.Ares_J_mol - low.Ares_J_mol) / (2.0 * drho)
    @test isapprox(central.Z, Z_from_A; rtol=2.0e-8, atol=2.0e-8)

    state = evaluate_state(T, central.P_Pa, x, m, sigma, epsilon, masses, kij, "stable")
    dT = T * 1.0e-5
    cold = evaluate_pressure(T - dT, rho, x, m, sigma, epsilon, kij)
    warm = evaluate_pressure(T + dT, rho, x, m, sigma, epsilon, kij)
    S_from_A = -(warm.Ares_J_mol - cold.Ares_J_mol) / (2.0 * dT)
    @test isapprox(state.Sres_J_mol_K, S_from_A; rtol=2.0e-7, atol=1.0e-6)

    permuted = evaluate_state(
        T, central.P_Pa, reverse(x), reverse(m), reverse(sigma),
        reverse(epsilon), reverse(masses), kij[[2, 1], [2, 1]], "stable",
    )
    @test isapprox(permuted.rho_mol_m3, state.rho_mol_m3; rtol=1.0e-11)
    @test isapprox(permuted.lnphi, reverse(state.lnphi); rtol=1.0e-9, atol=1.0e-10)

    zero_density = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0

    pure = evaluate_pressure(T, rho, [1.0], [m[1]], [sigma[1]], [epsilon[1]], zeros(1, 1))
    endpoint = evaluate_pressure(T, rho, [1.0, 0.0], m, sigma, epsilon, kij)
    @test isapprox(pure.Z, endpoint.Z; rtol=1.0e-12)
    @test isapprox(pure.Ares_J_mol, endpoint.Ares_J_mol; rtol=1.0e-12)
end

@testset "Binary and pure-endpoint coexistence" begin
    x, m, sigma, epsilon, masses, kij = parameters((1, 2), 0.2, 0.03)
    T = 110.0
    bubble = bubble_point(T, x, m, sigma, epsilon, masses, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test all(v -> 0.0 < v < 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(T, bubble.P_Pa, x, m, sigma, epsilon, masses, kij, "liquid")
        vapor = evaluate_state(
            T, bubble.P_Pa, bubble.y_vapor, m, sigma, epsilon, masses, kij, "vapor",
        )
        residual = log.(x) .+ liquid.lnphi .-
                   log.(bubble.y_vapor) .- vapor.lnphi
        @test maximum(abs, residual) < 1.0e-7
        @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1.0e-8)
        @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1.0e-8)
    end

    endpoint = bubble_point(T, [0.0, 1.0], m, sigma, epsilon, masses, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        liquid = evaluate_state(
            T, endpoint.P_Pa, [0.0, 1.0], m, sigma, epsilon, masses, kij, "liquid",
        )
        vapor = evaluate_state(
            T, endpoint.P_Pa, [0.0, 1.0], m, sigma, epsilon, masses, kij, "vapor",
        )
        @test abs(liquid.lnphi[2] - vapor.lnphi[2]) < 1.0e-7
    end

    absent = bubble_point(1000.0, [0.0, 1.0], m, sigma, epsilon, masses, kij)
    @test !absent.converged
    @test isnan(absent.P_Pa)
end

@testset "Input validation" begin
    x, m, sigma, epsilon, masses, kij = parameters((1, 2), 0.5, 0.03)
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.4, 0.4], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [-0.1, 1.1], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, [1.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, x, m, sigma, epsilon, [0.0 0.03; 0.02 0.0],
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, x, m, sigma, epsilon, [0.1 0.03; 0.03 0.0],
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, x, m, sigma, epsilon, masses, kij, "stable",
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, x, m, sigma, epsilon, masses, kij, "unknown",
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, x, m, sigma, epsilon, [28.0, 0.0], kij, "stable",
    )
    @test_throws DomainError evaluate_pressure(300.0, 1.0e9, x, m, sigma, epsilon, kij)
end