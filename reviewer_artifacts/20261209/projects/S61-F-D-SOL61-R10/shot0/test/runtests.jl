using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

# Public fixtures are used only in this test file, never in the EOS.
const COMPONENTS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

function parameters(indices, interaction=0.0)
    c = COMPONENTS[indices]
    n = length(c)
    K = zeros(n, n)
    if n == 2
        K[1, 2] = interaction
        K[2, 1] = interaction
    end
    return ([p.m for p in c], [p.sigma for p in c],
            [p.epsilon for p in c], [p.mass for p in c], K)
end

# (component indices, kij, T_C, P_bar, x1, rho, Z, Ares, Hres, Sres)
const PUBLIC_ROWS = [
    ([1], 0.000, 25.0, 10.0, 1.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ([1], 0.000, 25.0, 100.0, 1.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ([2], 0.000, 25.0, 10.0, 1.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ([2], 0.000, 25.0, 100.0, 1.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ([3], 0.000, 150.0, 10.0, 1.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ([3], 0.000, 150.0, 100.0, 1.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ([4], 0.000, 275.0, 10.0, 1.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ([4], 0.000, 275.0, 100.0, 1.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ([1, 2], 0.030, 25.0, 20.0, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ([1, 2], 0.030, 25.0, 80.0, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ([1, 2], 0.030, 25.0, 80.0, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ([1, 2], 0.030, 25.0, 80.0, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ([2, 3], 0.000, 150.0, 20.0, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ([2, 3], 0.000, 150.0, 80.0, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ([2, 3], 0.000, 150.0, 80.0, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ([2, 3], 0.000, 150.0, 80.0, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ([3, 4], 0.000, 275.0, 20.0, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ([3, 4], 0.000, 275.0, 80.0, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ([3, 4], 0.000, 275.0, 80.0, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ([3, 4], 0.000, 275.0, 80.0, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Twenty frozen public states" begin
    for (indices, k, tc, pb, x1, rho, z, a, h, entropy) in PUBLIC_ROWS
        m, sigma, epsilon, mass, K = parameters(indices, k)
        x = length(indices) == 1 ? [1.0] : [x1, 1.0 - x1]
        T = tc + 273.15
        P = pb * 1.0e5
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")
        @test s.converged
        if s.converged
            # References are displayed rounded values from a separate calculator.
            @test isapprox(s.rho_mol_m3, rho; rtol=1.0e-3, atol=0.02)
            @test isapprox(s.Z, z; rtol=5.0e-4, atol=1.0e-4)
            @test isapprox(s.Ares_J_mol, a; rtol=2.0e-3, atol=0.08)
            @test isapprox(s.Hres_J_mol, h; rtol=2.0e-3, atol=0.5)
            @test isapprox(s.Sres_J_mol_K, entropy; rtol=2.0e-3, atol=0.005)

            p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, K)
            @test p.converged
            @test isapprox(p.P_Pa, P; rtol=1.0e-8)
            @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol=1.0e-11, atol=1.0e-9)
            @test isapprox(s.Z, s.Z_from_helmholtz; rtol=1.0e-9, atol=1.0e-10)
            @test isapprox(s.Hres_J_mol,
                           s.Ares_J_mol + T * s.Sres_J_mol_K +
                           R * T * (s.Z - 1.0); rtol=1.0e-11, atol=1.0e-8)
            @test isapprox(s.Sres_PT_J_mol_K,
                           s.Sres_J_mol_K + R * log(s.Z); atol=1.0e-11)
            @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T);
                           rtol=1.0e-10, atol=1.0e-11)
        end
    end
end

@testset "Dilute limit and validation" begin
    m, sigma, epsilon, mass, K = parameters([2])
    zero = evaluate_pressure(298.15, 0.0, [1.0], m, sigma, epsilon, K)
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0

    dilute = evaluate_pressure(298.15, 1.0e-6, [1.0], m, sigma, epsilon, K)
    @test dilute.converged
    @test abs(dilute.Z - 1.0) < 1.0e-8
    @test abs(dilute.Ares_J_mol) < 1.0e-5

    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e5, [1.0], m, sigma, epsilon, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        298.15, 0.0, [1.0], m, sigma, epsilon, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        298.15, 1.0e5, [1.0], m, sigma, epsilon, mass, K, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        298.15, -1.0, [1.0], m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(
        298.15, 1.0, [0.5], m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(
        298.15, 1.0, [1.0], [-1.0], sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(
        298.15, 1.0, [1.0], m, sigma, epsilon, ones(2, 2))
    @test_throws DomainError evaluate_pressure(
        298.15, 1.0e8, [1.0], m, sigma, epsilon, K)

    argon = evaluate_state(300.0, 1.0e5, [1.0], [0.9285], [3.4784],
                           [122.23], [39.948], zeros(1, 1), "stable")
    @test argon.converged

    mm, ss, ee, masses, KK = parameters([1, 2], 0.03)
    @test_throws ArgumentError evaluate_pressure(
        298.15, 100.0, [0.5, 0.5], mm, ss, ee, [0.0 0.03; 0.04 0.0])
    @test_throws ArgumentError evaluate_pressure(
        298.15, 100.0, [-0.1, 1.1], mm, ss, ee, KK)
end

@testset "Component ordering and pure limits" begin
    m, sigma, epsilon, mass, K = parameters([1, 2], 0.03)
    x = [0.25, 0.75]
    s = evaluate_state(298.15, 8.0e6, x, m, sigma, epsilon, mass, K, "stable")
    reversed = evaluate_state(298.15, 8.0e6, reverse(x), reverse(m),
        reverse(sigma), reverse(epsilon), reverse(mass), K[end:-1:1, end:-1:1], "stable")
    @test s.converged && reversed.converged
    if s.converged && reversed.converged
        @test isapprox(s.rho_mol_m3, reversed.rho_mol_m3; rtol=1.0e-9)
        @test isapprox(s.Ares_J_mol, reversed.Ares_J_mol; rtol=1.0e-9)
        @test all(isapprox.(s.lnphi, reverse(reversed.lnphi); rtol=1.0e-8, atol=1.0e-10))
    end

    mixture = evaluate_state(298.15, 1.0e6, [0.0, 1.0],
        m, sigma, epsilon, mass, K, "stable")
    mp, sp, ep, massp, Kp = parameters([2])
    pure = evaluate_state(298.15, 1.0e6, [1.0], mp, sp, ep, massp, Kp, "stable")
    @test mixture.converged && pure.converged
    if mixture.converged && pure.converged
        @test isapprox(mixture.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-9)
        @test isapprox(mixture.Ares_J_mol, pure.Ares_J_mol; rtol=1.0e-9)
        @test isapprox(mixture.lnphi[2], pure.lnphi[1]; rtol=1.0e-8, atol=1.0e-10)
    end
end

@testset "Pure saturation and binary bubble closure" begin
    m, sigma, epsilon, mass, K = parameters([2])
    b = bubble_point(150.0, [1.0], m, sigma, epsilon, mass, K)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        liquid = evaluate_state(150.0, b.P_Pa, [1.0],
            m, sigma, epsilon, mass, K, "liquid")
        vapor = evaluate_state(150.0, b.P_Pa, [1.0],
            m, sigma, epsilon, mass, K, "vapor")
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            @test abs(liquid.lnphi[1] - vapor.lnphi[1]) < 2.0e-6
        end
    end

    m, sigma, epsilon, mass, K = parameters([3, 4])
    x = [0.4, 0.6]
    b = bubble_point(330.0, x, m, sigma, epsilon, mass, K)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test all(t -> 0.0 < t < 1.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        liquid = evaluate_state(330.0, b.P_Pa, x,
            m, sigma, epsilon, mass, K, "liquid")
        vapor = evaluate_state(330.0, b.P_Pa, b.y_vapor,
            m, sigma, epsilon, mass, K, "vapor")
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            balance = log.(x) .+ liquid.lnphi .-
                      log.(b.y_vapor) .- vapor.lnphi
            @test maximum(abs.(balance)) < 2.0e-6
            @test liquid.dP_drho > 0.0
            @test vapor.dP_drho > 0.0
        end
    end

    endpoint = bubble_point(330.0, [0.0, 1.0], m, sigma, epsilon, mass, K)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
    end

    supercritical = bubble_point(400.0, [1.0], [1.0], [3.7039],
                                [150.03], [16.0425], zeros(1, 1))
    @test !supercritical.converged
end