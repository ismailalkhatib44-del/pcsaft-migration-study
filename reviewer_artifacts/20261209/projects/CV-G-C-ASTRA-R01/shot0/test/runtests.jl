using Test
using GrossPCSAFT

const PARAMETERS = [
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0000, 3.7039, 150.030, 16.0425),
    (2.0020, 3.6184, 208.110, 44.0956),
    (3.0576, 3.7983, 236.770, 86.1754),
]

function parameters(indices)
    return ([PARAMETERS[i][1] for i in indices],
            [PARAMETERS[i][2] for i in indices],
            [PARAMETERS[i][3] for i in indices],
            [PARAMETERS[i][4] for i in indices])
end

# Component indices, T/K, P/Pa, x1, kij, density, Z, Ares, Hres, Sres(T,rho).
const PUBLIC_CASES = [
    ([1], 298.15, 1e6, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ([1], 298.15, 1e7, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1e6, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ([2], 298.15, 1e7, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1e6, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ([3], 423.15, 1e7, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1e6, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ([4], 548.15, 1e7, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ([1, 2], 298.15, 2e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ([1, 2], 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ([1, 2], 298.15, 8e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ([1, 2], 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ([2, 3], 423.15, 2e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ([2, 3], 423.15, 8e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ([2, 3], 423.15, 8e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ([2, 3], 423.15, 8e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ([3, 4], 548.15, 2e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ([3, 4], 548.15, 8e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ([3, 4], 548.15, 8e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ([3, 4], 548.15, 8e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
]

@testset "Supplied public states" begin
    for (index, row) in enumerate(PUBLIC_CASES)
        indices, T, P, x1, interaction, rho, Z, A, H, S = row
        m, sigma, epsilon, mass = parameters(indices)
        n = length(indices)
        x = n == 1 ? [1.0] : [x1, 1 - x1]
        k = zeros(n, n)
        if n == 2
            k[1, 2] = interaction
            k[2, 1] = interaction
        end
        state = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @testset "PUB-$index" begin
            @test state.converged
            # References are rounded displays and can use older physical constants.
            @test isapprox(state.rho_mol_m3, rho; rtol=5e-4, atol=0.02)
            @test isapprox(state.Z, Z; rtol=2e-4, atol=7e-5)
            @test isapprox(state.Ares_J_mol, A; rtol=5e-4, atol=0.05)
            @test isapprox(state.Hres_J_mol, H; rtol=5e-4, atol=0.2)
            @test isapprox(state.Sres_J_mol_K, S; rtol=8e-4, atol=0.001)
            fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, k)
            @test isapprox(fixed.P_Pa, P; rtol=3e-9, atol=2e-5)
        end
    end
end

@testset "Thermodynamic identities and derivatives" begin
    m, sigma, epsilon, mass = parameters([1, 2])
    x = [0.37, 0.63]
    k = [0.0 0.03; 0.03 0.0]
    T, P = 300.0, 6e6
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    rho = s.rho_mol_m3
    drho = 1e-4 * rho
    plus = evaluate_pressure(T, rho + drho, x, m, sigma, epsilon, k)
    minus = evaluate_pressure(T, rho - drho, x, m, sigma, epsilon, k)
    z_from_a = 1 + rho * (plus.Ares_J_mol - minus.Ares_J_mol) / (2 * drho * R * T)
    @test isapprox(s.Z, z_from_a; rtol=2e-7, atol=2e-8)

    dt = 0.01
    hot = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, k)
    cold = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, k)
    da_dT = (hot.Ares_J_mol / (R * (T + dt)) -
             cold.Ares_J_mol / (R * (T - dt))) / (2 * dt)
    h_from_a = R * T * (-T * da_dT + s.Z - 1)
    @test isapprox(s.Hres_J_mol, h_from_a; rtol=2e-6, atol=1e-4)
    @test isapprox(s.Gres_J_mol, s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
                   rtol=1e-12, atol=1e-9)
    @test isapprox(s.Gres_J_mol / (R * T), sum(x .* s.lnphi);
                   rtol=1e-11, atol=1e-12)
    @test isapprox(s.Sres_J_mol_K,
                   (s.Hres_J_mol - R * T * (s.Z - 1) - s.Ares_J_mol) / T;
                   rtol=1e-12, atol=1e-12)

    reverse_state = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
        reverse(epsilon), reverse(mass), k[[2, 1], [2, 1]], "stable")
    @test isapprox(s.rho_mol_m3, reverse_state.rho_mol_m3; rtol=1e-11)
    @test isapprox(s.lnphi, reverse(reverse_state.lnphi); rtol=1e-10, atol=1e-12)
end

@testset "Ideal limit and pure endpoints" begin
    m, sigma, epsilon, mass = parameters([2])
    k = zeros(1, 1)
    zero_density = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, k)
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0
    dilute = evaluate_state(300.0, 1e-3, [1.0], m, sigma, epsilon, mass, k, "vapor")
    @test abs(dilute.Z - 1) < 1e-8
    @test maximum(abs, dilute.lnphi) < 1e-8

    mb, sb, eb, wb = parameters([2, 3])
    binary = evaluate_state(300.0, 1e6, [1.0, 0.0], mb, sb, eb, wb,
                            zeros(2, 2), "stable")
    pure = evaluate_state(300.0, 1e6, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test isapprox(binary.rho_mol_m3, pure.rho_mol_m3; rtol=1e-11)
    @test isapprox(binary.lnphi[1], pure.lnphi[1]; rtol=1e-10, atol=1e-12)
end

@testset "Density branches" begin
    m, sigma, epsilon, mass = parameters([2])
    args = (150.0, 5e5, [1.0], m, sigma, epsilon, mass, zeros(1, 1))
    vapor = evaluate_state(args..., "vapor")
    liquid = evaluate_state(args..., "liquid")
    stable = evaluate_state(args..., "stable")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    @test stable.Gres_J_mol <= min(vapor.Gres_J_mol, liquid.Gres_J_mol) + 1e-7
end

@testset "Binary bubble equilibrium" begin
    m, sigma, epsilon, mass = parameters([3, 4])
    T = 300.0
    x = [0.5, 0.5]
    k = zeros(2, 2)
    b = bubble_point(T, x, m, sigma, epsilon, mass, k)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > 1.001 * b.rho_vapor_mol_m3
        L = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        V = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, k, "vapor")
        @test maximum(abs, log.(x) .+ L.lnphi .-
                            log.(b.y_vapor) .- V.lnphi) < 1e-6
        @test isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
    end
end

@testset "Invalid inputs" begin
    m, sigma, epsilon, mass = parameters([1, 2])
    k = zeros(2, 2)
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, [0.5, 0.5], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [0.5, 0.5], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.2, 0.2], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [-0.1, 1.1], m, sigma, epsilon, k)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 100.0, [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5, 0.5],
        m, sigma, epsilon, [0.0 0.03; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [0.5, 0.5],
        m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.5, 0.5],
        m, sigma, epsilon, mass, k, "unknown")
end