using Test
using TitanPCSAFT

const COMPONENTS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

function parameters(ids, k=0.0)
    selected = COMPONENTS[ids]
    n = length(ids)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = kij[2, 1] = k
    end
    return ([c.m for c in selected], [c.sigma for c in selected],
            [c.epsilon for c in selected], [c.mass for c in selected], kij)
end

# Frozen public values are used only in this test file.
# Columns: T, P, component IDs, x1, kij, rho, Z, Ares, Hres, Sres.
const PUBLIC_ROWS = [
    (298.15, 1e6, [1], 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, [1], 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, [2], 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, [2], 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, [3], 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, [3], 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, [4], 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, [4], 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, [1,2], 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, [1,2], 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, [1,2], 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, [1,2], 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, [2,3], 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, [2,3], 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, [2,3], 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, [2,3], 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, [3,4], 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, [3,4], 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, [3,4], 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, [3,4], 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Frozen public homogeneous states" begin
    for (T, P, ids, x1, k, rho, z, a, h, s) in PUBLIC_ROWS
        m, sigma, epsilon, masses, kij = parameters(ids, k)
        x = length(ids) == 1 ? [1.0] : [x1, 1 - x1]
        result = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
        @test result.converged
        @test isapprox(result.rho_mol_m3, rho; rtol=4e-4, atol=0.015)
        @test isapprox(result.Z, z; rtol=2e-4, atol=6e-5)
        @test isapprox(result.Ares_J_mol, a; rtol=4e-4, atol=0.04)
        @test isapprox(result.Hres_J_mol, h; rtol=4e-4, atol=0.1)
        @test isapprox(result.Sres_J_mol_K, s; rtol=5e-4, atol=6e-4)
        back = evaluate_pressure(T, result.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test back.converged
        @test isapprox(back.P_Pa, P; rtol=3e-9, atol=3e-6)
    end
end

@testset "Limits, thermodynamic derivative, and component order" begin
    m, sigma, epsilon, masses, kij = parameters([1, 2], 0.03)
    x = [0.27, 0.73]
    zero_state = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_pressure(300.0, 1e-6, x, m, sigma, epsilon, kij)
    @test isapprox(dilute.Z, 1; atol=1e-8)

    rho = 1500.0
    dr = 0.01
    center = evaluate_pressure(300.0, rho, x, m, sigma, epsilon, kij)
    plus = evaluate_pressure(300.0, rho + dr, x, m, sigma, epsilon, kij)
    minus = evaluate_pressure(300.0, rho - dr, x, m, sigma, epsilon, kij)
    derivative = (plus.Ares_J_mol - minus.Ares_J_mol) / (2dr)
    @test isapprox(center.P_Pa, rho * R * 300.0 + rho^2 * derivative; rtol=2e-7)

    s1 = evaluate_state(300.0, 4e6, x, m, sigma, epsilon, masses, kij, "stable")
    s2 = evaluate_state(300.0, 4e6, reverse(x), reverse(m), reverse(sigma),
                        reverse(epsilon), reverse(masses), kij[[2,1],[2,1]], "stable")
    @test s1.converged && s2.converged
    @test isapprox(s1.rho_mol_m3, s2.rho_mol_m3; rtol=1e-10)
    @test isapprox(s1.lnphi, reverse(s2.lnphi); rtol=1e-9, atol=1e-10)
    @test isapprox(sum(x .* s1.mu_res_RT),
                   s1.Ares_J_mol / (R * 300.0) + s1.Z - 1; atol=1e-10)

    pure_m, pure_s, pure_e, pure_mass, pure_k = parameters([2])
    endpoint = evaluate_pressure(300.0, rho, [0.0, 1.0], m, sigma, epsilon, kij)
    pure = evaluate_pressure(300.0, rho, [1.0], pure_m, pure_s, pure_e, pure_k)
    @test isapprox(endpoint.P_Pa, pure.P_Pa; rtol=1e-12)
    @test isapprox(endpoint.Ares_J_mol, pure.Ares_J_mol; rtol=1e-12)
end

@testset "Titan vapor/liquid branches and binary equilibrium" begin
    m, sigma, epsilon, masses, kij = parameters([1, 2], 0.03)
    x = [0.2, 0.8]
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "vapor")
    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "liquid")
    @test vapor.converged && liquid.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3

    bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test all(t -> 0 <= t <= 1, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(110.0, bubble.P_Pa, x, m, sigma, epsilon, masses, kij, "liquid")
        v = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                           m, sigma, epsilon, masses, kij, "vapor")
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(bubble.y_vapor) .- v.lnphi)) < 1e-7
    end
end

@testset "Input validation" begin
    m, sigma, epsilon, masses, kij = parameters([1, 2], 0.03)
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [0.2, 0.8], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [0.2, 0.8], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.2, 0.7], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.2, 1.2], m, sigma, epsilon, kij)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, [0.2, 0.8], [1.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.2, 0.8], m, sigma, epsilon, [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [0.2, 0.8], m, sigma, epsilon, masses, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.2, 0.8], m, sigma, epsilon, masses, kij, "unknown")
end