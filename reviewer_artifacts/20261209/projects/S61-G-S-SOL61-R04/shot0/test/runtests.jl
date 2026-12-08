using Test
using PCSAFT

const COMPONENTS = (
    (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
)

# Validation data only. No reference rows are used by the implementation.
# T(K), P(Pa), component indices, x1, kij, rho, Z, Ares, Hres, Sres(T,rho).
const PUBLIC_ROWS = (
    (298.15, 1.0e6, 1, 0, 1.00, 0.000, 404.64, 0.9969,
     -7.9182, -68.22, -0.1768),
    (298.15, 1.0e7, 1, 0, 1.00, 0.000, 4062.73, 0.9929,
     -50.5755, -608.18, -1.8113),
    (298.15, 1.0e6, 2, 0, 1.00, 0.000, 411.07, 0.9813,
     -46.8815, -163.74, -0.2367),
    (298.15, 1.0e7, 2, 0, 1.00, 0.000, 4815.90, 0.8376,
     -478.8895, -1693.05, -2.7223),
    (423.15, 1.0e6, 3, 0, 1.00, 0.000, 301.06, 0.9441,
     -199.8159, -615.21, -0.5170),
    (423.15, 1.0e7, 3, 0, 1.00, 0.000, 5864.61, 0.4847,
     -2836.5004, -8681.56, -9.5284),
    (548.15, 1.0e6, 4, 0, 1.00, 0.000, 243.31, 0.9018,
     -462.6493, -1444.48, -0.9745),
    (548.15, 1.0e7, 4, 0, 1.00, 0.000, 4475.52, 0.4903,
     -5208.2323, -17111.90, -17.4778),
    (298.15, 2.0e6, 1, 2, 0.50, 0.030, 822.09, 0.9814,
     -47.8709, -216.35, -0.4103),
    (298.15, 8.0e6, 1, 2, 0.25, 0.030, 3561.67, 0.9061,
     -269.2326, -1067.81, -1.8976),
    (298.15, 8.0e6, 1, 2, 0.50, 0.030, 3431.49, 0.9405,
     -177.2957, -837.18, -1.7182),
    (298.15, 8.0e6, 1, 2, 0.75, 0.030, 3333.73, 0.9680,
     -103.8937, -651.16, -1.5698),
    (423.15, 2.0e6, 2, 3, 0.50, 0.000, 596.37, 0.9532,
     -169.1060, -580.44, -0.5830),
    (423.15, 8.0e6, 2, 3, 0.25, 0.000, 3259.66, 0.6976,
     -1287.0971, -4100.81, -4.1349),
    (423.15, 8.0e6, 2, 3, 0.50, 0.000, 2751.76, 0.8263,
     -706.2933, -2441.60, -2.6569),
    (423.15, 8.0e6, 2, 3, 0.75, 0.000, 2483.84, 0.9155,
     -339.8320, -1374.14, -1.7414),
    (548.15, 2.0e6, 3, 4, 0.50, 0.000, 491.64, 0.8926,
     -512.7661, -1676.75, -1.2304),
    (548.15, 8.0e6, 3, 4, 0.25, 0.000, 3525.82, 0.4978,
     -3623.4371, -11748.81, -10.6481),
    (548.15, 8.0e6, 3, 4, 0.50, 0.000, 2820.63, 0.6223,
     -2363.0848, -7785.79, -6.7525),
    (548.15, 8.0e6, 3, 4, 0.75, 0.000, 2363.49, 0.7427,
     -1472.5881, -5068.77, -4.4211)
)

function parameters(indices)
    c = [COMPONENTS[i] for i in indices]
    (
        m=[q.m for q in c],
        sigma=[q.sigma for q in c],
        epsilon=[q.epsilon for q in c],
        mass=[q.mass for q in c]
    )
end

@testset "Frozen public reference states" begin
    for row in PUBLIC_ROWS
        T, P, i, j, x1, interaction, rho, z, a, h, entropy = row
        par = parameters(j == 0 ? [i] : [i, j])
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        k = zeros(length(x), length(x))
        if j != 0
            k[1, 2] = interaction
            k[2, 1] = interaction
        end
        s = evaluate_state(T, P, x, par.m, par.sigma, par.epsilon,
                           par.mass, k, "stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, rho; rtol=3.0e-4, atol=0.02)
            @test isapprox(s.Z, z; atol=1.0e-4)
            @test isapprox(s.Ares_J_mol, a; rtol=5.0e-4, atol=0.05)
            @test isapprox(s.Hres_J_mol, h; rtol=5.0e-4, atol=0.15)
            @test isapprox(s.Sres_J_mol_K, entropy; rtol=2.0e-3, atol=0.005)

            p = evaluate_pressure(T, s.rho_mol_m3, x, par.m,
                                  par.sigma, par.epsilon, k)
            @test p.converged
            @test isapprox(p.P_Pa, P; rtol=2.0e-9, atol=2.0e-5)
            @test isapprox(p.Ares_J_mol, s.Ares_J_mol; atol=1.0e-9)
            @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T);
                           atol=2.0e-10, rtol=2.0e-10)
            @test isapprox(s.Hres_J_mol - T * s.Sres_PT_J_mol_K,
                           s.Gres_J_mol; atol=2.0e-8, rtol=2.0e-12)
            @test isapprox(s.Sres_PT_J_mol_K,
                           s.Sres_J_mol_K + R * log(s.Z); atol=1.0e-12)
        end
    end
end

@testset "Temperature derivative and component permutation" begin
    par = parameters([1, 2])
    T, P = 298.15, 8.0e6
    x = [0.25, 0.75]
    k = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(T, P, x, par.m, par.sigma, par.epsilon,
                       par.mass, k, "stable")
    @test s.converged
    if s.converged
        dt = 0.002
        plus = evaluate_pressure(T + dt, s.rho_mol_m3, x, par.m,
                                 par.sigma, par.epsilon, k)
        minus = evaluate_pressure(T - dt, s.rho_mol_m3, x, par.m,
                                  par.sigma, par.epsilon, k)
        ap = plus.Ares_J_mol / (R * (T + dt))
        am = minus.Ares_J_mol / (R * (T - dt))
        derivative = (ap - am) / (2.0 * dt)
        expected_h = R * T * (-T * derivative + s.Z - 1.0)
        @test isapprox(expected_h, s.Hres_J_mol; rtol=2.0e-7, atol=1.0e-4)

        perm = [2, 1]
        reversed = evaluate_state(T, P, x[perm], par.m[perm],
                                  par.sigma[perm], par.epsilon[perm],
                                  par.mass[perm], k[perm, perm], "stable")
        @test reversed.converged
        @test isapprox(reversed.rho_mol_m3, s.rho_mol_m3; rtol=1.0e-10)
        @test isapprox(reversed.lnphi[perm], s.lnphi; atol=1.0e-10)
    end
end

@testset "Ideal limit and validation" begin
    par = parameters([2])
    k = zeros(1, 1)
    p = evaluate_pressure(300.0, 0.0, [1.0], par.m, par.sigma, par.epsilon, k)
    @test p.converged
    @test p.P_Pa == 0.0
    @test p.Z == 1.0
    @test p.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1.0e-6, [1.0], par.m,
                               par.sigma, par.epsilon, k)
    @test isapprox(dilute.P_Pa, 1.0e-6 * R * 300.0; rtol=1.0e-8)

    @test_throws DomainError evaluate_state(
        0.0, 1.0e5, [1.0], par.m, par.sigma, par.epsilon,
        par.mass, k, "stable")
    @test_throws DomainError evaluate_state(
        300.0, -1.0, [1.0], par.m, par.sigma, par.epsilon,
        par.mass, k, "stable")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.4], par.m, par.sigma, par.epsilon, k)
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], par.m, par.sigma, par.epsilon, zeros(2, 2))
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [1.0], par.m, par.sigma, par.epsilon,
        par.mass, k, "unknown")
    @test_throws DomainError evaluate_pressure(
        300.0, -1.0, [1.0], par.m, par.sigma, par.epsilon, k)

    binary = parameters([2, 3])
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], binary.m, binary.sigma, binary.epsilon,
        [0.0 0.1; 0.0 0.0])
end

@testset "Pure saturation and density branches" begin
    par = parameters([3])
    x, k = [1.0], zeros(1, 1)
    sat = bubble_point(300.0, x, par.m, par.sigma, par.epsilon, par.mass, k)
    @test sat.converged
    if sat.converged
        @test 1.0e5 < sat.P_Pa < 2.0e6
        @test sat.rho_liquid_mol_m3 > 5.0 * sat.rho_vapor_mol_m3
        liquid = evaluate_state(300.0, sat.P_Pa, x, par.m, par.sigma,
                                par.epsilon, par.mass, k, "liquid")
        vapor = evaluate_state(300.0, sat.P_Pa, x, par.m, par.sigma,
                               par.epsilon, par.mass, k, "vapor")
        @test liquid.converged && vapor.converged
        @test abs(liquid.lnphi[1] - vapor.lnphi[1]) < 2.0e-6
    end

    methane = parameters([2])
    absent = bubble_point(298.15, [1.0], methane.m, methane.sigma,
                          methane.epsilon, methane.mass, zeros(1, 1))
    @test !absent.converged
end

@testset "Binary bubble fugacity equality" begin
    par = parameters([3, 4])
    x, k = [0.4, 0.6], zeros(2, 2)
    bubble = bubble_point(300.0, x, par.m, par.sigma, par.epsilon, par.mass, k)
    @test bubble.converged
    if bubble.converged
        y = bubble.y_vapor
        @test all(v -> v > 0.0, y)
        @test isapprox(sum(y), 1.0; atol=1.0e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3

        liquid = evaluate_state(300.0, bubble.P_Pa, x, par.m, par.sigma,
                                par.epsilon, par.mass, k, "liquid")
        vapor = evaluate_state(300.0, bubble.P_Pa, y, par.m, par.sigma,
                               par.epsilon, par.mass, k, "vapor")
        @test liquid.converged && vapor.converged
        residual = log.(x) .+ liquid.lnphi .- log.(y) .- vapor.lnphi
        @test maximum(abs.(residual)) < 2.0e-6

        pl = evaluate_pressure(300.0, bubble.rho_liquid_mol_m3, x,
                               par.m, par.sigma, par.epsilon, k)
        pv = evaluate_pressure(300.0, bubble.rho_vapor_mol_m3, y,
                               par.m, par.sigma, par.epsilon, k)
        @test isapprox(pl.P_Pa, bubble.P_Pa; rtol=2.0e-8, atol=2.0e-5)
        @test isapprox(pv.P_Pa, bubble.P_Pa; rtol=2.0e-8, atol=2.0e-5)
    end
end