using Test
using FrozenPCSAFT

const PARAMETERS = [
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770)
]

function inputs(indices, interaction=0.0)
    p = PARAMETERS[indices]
    mass = [a[1] for a in p]
    m = [a[2] for a in p]
    sigma = [a[3] for a in p]
    epsilon = [a[4] for a in p]
    kij = zeros(length(indices), length(indices))
    if length(indices) == 2
        kij[1, 2] = kij[2, 1] = interaction
    end
    return m, sigma, epsilon, mass, kij
end

# Supplied public validation data only; never used by the implementation.
# T in Celsius, P in bar, component indices, x1, kij, rho, Z, A, H, Sv.
const PUBLIC = [
    (25.0, 10.0, [1], 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (25.0, 100.0, [1], 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (25.0, 10.0, [2], 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (25.0, 100.0, [2], 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (150.0, 10.0, [3], 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (150.0, 100.0, [3], 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (275.0, 10.0, [4], 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (275.0, 100.0, [4], 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (25.0, 20.0, [1,2], 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (25.0, 80.0, [1,2], 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (25.0, 80.0, [1,2], 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (25.0, 80.0, [1,2], 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (150.0, 20.0, [2,3], 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (150.0, 80.0, [2,3], 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (150.0, 80.0, [2,3], 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (150.0, 80.0, [2,3], 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (275.0, 20.0, [3,4], 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (275.0, 80.0, [3,4], 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (275.0, 80.0, [3,4], 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (275.0, 80.0, [3,4], 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public states and pressure round trips" begin
    for row in PUBLIC
        tc, pbar, indices, x1, k, rho, Z, A, H, S = row
        m, sigma, epsilon, mass, kij = inputs(indices, k)
        x = length(indices) == 1 ? [1.0] : [x1, 1.0 - x1]
        T = tc + 273.15
        P = pbar * 1e5
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, rho; rtol=1e-3, atol=0.06)
            @test isapprox(s.Z, Z; rtol=3e-4, atol=1e-4)
            @test isapprox(s.Ares_J_mol, A; rtol=2e-3, atol=0.2)
            @test isapprox(s.Hres_J_mol, H; rtol=2e-3, atol=2.0)
            @test isapprox(s.Sres_J_mol_K, S; rtol=3e-3, atol=0.006)
            p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
            @test p.converged
            @test isapprox(p.P_Pa, P; rtol=1e-8)
            @test isapprox(s.Hres_J_mol,
                           s.Ares_J_mol + T * s.Sres_J_mol_K +
                           R * T * (s.Z - 1.0); rtol=2e-12, atol=1e-9)
            @test isapprox(s.Sres_PT_J_mol_K,
                           s.Sres_J_mol_K + R * log(s.Z); atol=1e-12)
            @test isapprox(s.Gres_J_mol,
                           s.Hres_J_mol - T * s.Sres_PT_J_mol_K;
                           rtol=2e-12, atol=1e-9)
            @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T);
                           atol=2e-12)
        end
    end
end

@testset "Limits and derivatives" begin
    m, sigma, epsilon, mass, kij = inputs([1, 2], 0.03)
    x = [0.3, 0.7]
    T = 298.15
    p0 = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test p0.converged
    @test p0.P_Pa == 0.0
    @test p0.Z == 1.0
    @test p0.Ares_J_mol == 0.0
    dilute = evaluate_pressure(T, 1e-7, x, m, sigma, epsilon, kij)
    @test isapprox(dilute.Z, 1.0; atol=1e-9)

    s = evaluate_state(T, 8e6, x, m, sigma, epsilon, mass, kij, "stable")
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        dr = rho * 2e-5
        pm = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, kij)
        pp = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, kij)
        derivative = (pp.Ares_J_mol - pm.Ares_J_mol) / (2dr * R * T)
        @test isapprox(rho * derivative, s.Z - 1.0; rtol=2e-6, atol=1e-8)

        dt = 0.002
        tm = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, kij)
        tp = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, kij)
        aT = (tp.Ares_J_mol / (R * (T + dt)) -
              tm.Ares_J_mol / (R * (T - dt))) / (2dt)
        @test isapprox(s.Hres_J_mol,
                       R * T * (-T * aT + s.Z - 1.0);
                       rtol=2e-6, atol=1e-5)

        reverse_state = evaluate_state(
            T, 8e6, reverse(x), reverse(m), reverse(sigma), reverse(epsilon),
            reverse(mass), kij[[2,1], [2,1]], "stable")
        @test reverse_state.converged
        @test isapprox(reverse_state.rho_mol_m3, rho; rtol=1e-10)
        @test isapprox(reverse_state.Hres_J_mol, s.Hres_J_mol; rtol=1e-10)
        @test all(isapprox.(reverse_state.lnphi, reverse(s.lnphi); atol=1e-10))
    end
end

@testset "Pure and binary coexistence" begin
    m, sigma, epsilon, mass, kij = inputs([2])
    pure = bubble_point(150.0, [1.0], m, sigma, epsilon, mass, kij)
    @test pure.converged
    if pure.converged
        @test pure.P_Pa > 0.0
        @test pure.rho_liquid_mol_m3 > pure.rho_vapor_mol_m3
        l = evaluate_state(150.0, pure.P_Pa, [1.0], m, sigma, epsilon,
                           mass, kij, "liquid")
        v = evaluate_state(150.0, pure.P_Pa, [1.0], m, sigma, epsilon,
                           mass, kij, "vapor")
        @test l.converged && v.converged
        @test isapprox(l.lnphi[1], v.lnphi[1]; atol=1e-7)
    end

    m, sigma, epsilon, mass, kij = inputs([3, 4])
    x = [0.5, 0.5]
    b = bubble_point(300.0, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.y_vapor[1] > x[1]
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(300.0, b.P_Pa, x, m, sigma, epsilon,
                           mass, kij, "liquid")
        v = evaluate_state(300.0, b.P_Pa, b.y_vapor, m, sigma, epsilon,
                           mass, kij, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(b.y_vapor) .- v.lnphi)) < 1e-6
    end
end

@testset "Input rejection and saturation failure" begin
    m, sigma, epsilon, mass, kij = inputs([2])
    @test_throws ArgumentError evaluate_state(
        0.0, 1e5, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [0.5], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], m, sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [1.0], m, sigma, epsilon, zeros(2,2))
    supercritical = bubble_point(400.0, [1.0], m, sigma, epsilon, mass, kij)
    @test !supercritical.converged

    m, sigma, epsilon, mass, kij = inputs([1, 2])
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [0.5,0.5], m, sigma, epsilon, mass,
        [0.0 0.03; 0.04 0.0], "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [-0.1,1.1], m, sigma, epsilon, mass, kij, "stable")
end