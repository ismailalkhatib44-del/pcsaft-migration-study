using Test
using TitanPCSAFT

# Public values are used only as independent test assertions.
const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.2230, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.0300, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.1100, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.7700, mass=86.1754)
)

# (component indices, T K, P Pa, x1, kij, density, Ares, Hres, Sres)
const PUBLIC_CASES = (
    ((1,), 298.15, 1.0e6, 1.0, 0.0, 404.64, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1.0e7, 1.0, 0.0, 4062.73, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1.0e6, 1.0, 0.0, 411.07, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1.0e7, 1.0, 0.0, 4815.90, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1.0e6, 1.0, 0.0, 301.06, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1.0e7, 1.0, 0.0, 5864.61, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1.0e6, 1.0, 0.0, 243.31, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1.0e7, 1.0, 0.0, 4475.52, -5208.2323, -17111.90, -17.4778),
    ((1,2), 298.15, 2.0e6, 0.50, 0.03, 822.09, -47.8709, -216.35, -0.4103),
    ((1,2), 298.15, 8.0e6, 0.25, 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
    ((1,2), 298.15, 8.0e6, 0.50, 0.03, 3431.49, -177.2957, -837.18, -1.7182),
    ((1,2), 298.15, 8.0e6, 0.75, 0.03, 3333.73, -103.8937, -651.16, -1.5698),
    ((2,3), 423.15, 2.0e6, 0.50, 0.0, 596.37, -169.1060, -580.44, -0.5830),
    ((2,3), 423.15, 8.0e6, 0.25, 0.0, 3259.66, -1287.0971, -4100.81, -4.1349),
    ((2,3), 423.15, 8.0e6, 0.50, 0.0, 2751.76, -706.2933, -2441.60, -2.6569),
    ((2,3), 423.15, 8.0e6, 0.75, 0.0, 2483.84, -339.8320, -1374.14, -1.7414),
    ((3,4), 548.15, 2.0e6, 0.50, 0.0, 491.64, -512.7661, -1676.75, -1.2304),
    ((3,4), 548.15, 8.0e6, 0.25, 0.0, 3525.82, -3623.4371, -11748.81, -10.6481),
    ((3,4), 548.15, 8.0e6, 0.50, 0.0, 2820.63, -2363.0848, -7785.79, -6.7525),
    ((3,4), 548.15, 8.0e6, 0.75, 0.0, 2363.49, -1472.5881, -5068.77, -4.4211)
)

@testset "Supplied public states and identities" begin
    for row in PUBLIC_CASES
        ids, T, P, x1, k, rho_expected, A_expected, H_expected, S_expected = row
        c = [COMPONENTS[i] for i in ids]
        m = [v.m for v in c]
        sigma = [v.sigma for v in c]
        epsilon = [v.epsilon for v in c]
        mass = [v.mass for v in c]
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(length(ids), length(ids))
        if length(ids) == 2
            kij[1,2] = k
            kij[2,1] = k
        end
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho_expected; rtol=5.0e-4, atol=0.02)
        @test isapprox(s.Ares_J_mol, A_expected; rtol=5.0e-4, atol=0.05)
        @test isapprox(s.Hres_J_mol, H_expected; rtol=5.0e-4, atol=0.15)
        @test isapprox(s.Sres_J_mol_K, S_expected; rtol=8.0e-4, atol=0.002)
        @test isapprox(s.Z, P/(s.rho_mol_m3*R*T); rtol=2.0e-8)
        pressure = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test pressure.converged
        @test isapprox(pressure.P_Pa, P; rtol=2.0e-8)
        @test isapprox(s.Gres_J_mol,
                       s.Hres_J_mol - T*s.Sres_PT_J_mol_K;
                       rtol=1.0e-11, atol=1.0e-9)
        @test isapprox(sum(x .* s.lnphi),
                       s.Gres_J_mol/(R*T); rtol=1.0e-10, atol=1.0e-11)
    end
end

@testset "Dilute limit and pressure derivative" begin
    m = [1.8, 2.7]
    sigma = [3.4, 3.9]
    epsilon = [130.0, 240.0]
    kij = [0.0 0.025; 0.025 0.0]
    x = [0.3, 0.7]
    zero_state = evaluate_pressure(350.0, 0.0, x, m, sigma, epsilon, kij)
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_state(350.0, 0.01, x, m, sigma, epsilon,
                            [25.0, 70.0], kij, "vapor")
    @test abs(dilute.Z - 1.0) < 1.0e-7
    @test maximum(abs.(dilute.lnphi)) < 1.0e-6

    rho = 3000.0
    T = 350.0
    h = rho * 1.0e-5
    central = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    plus = evaluate_pressure(T, rho+h, x, m, sigma, epsilon, kij)
    minus = evaluate_pressure(T, rho-h, x, m, sigma, epsilon, kij)
    density_derivative = (plus.Ares_J_mol-minus.Ares_J_mol)/(2.0*h*R*T)
    @test isapprox(central.Z-1.0, rho*density_derivative;
                   rtol=2.0e-7, atol=1.0e-8)
end

@testset "Component permutation" begin
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s1 = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                        mass, kij, "liquid")
    s2 = evaluate_state(90.0, 150000.0, reverse(x), reverse(m),
                        reverse(sigma), reverse(epsilon), reverse(mass),
                        kij[[2,1],[2,1]], "liquid")
    @test isapprox(s1.rho_mol_m3, s2.rho_mol_m3; rtol=1.0e-11)
    @test isapprox(s1.Ares_J_mol, s2.Ares_J_mol; rtol=1.0e-11)
    @test isapprox(s1.Hres_J_mol, s2.Hres_J_mol; rtol=1.0e-11)
    @test isapprox(s1.lnphi, reverse(s2.lnphi); rtol=1.0e-10)
    @test isapprox(s1.rho_kg_m3,
                   s1.rho_mol_m3*sum(x .* mass)*1.0e-3; rtol=1.0e-13)
end

@testset "Titan binary bubble point" begin
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    result = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    @test result.converged
    if result.converged
        @test result.P_Pa > 0.0
        @test isapprox(sum(result.y_vapor), 1.0; atol=1.0e-14)
        @test all(v -> 0.0 < v < 1.0, result.y_vapor)
        @test result.rho_liquid_mol_m3 > result.rho_vapor_mol_m3
        L = evaluate_state(110.0, result.P_Pa, x, m, sigma, epsilon,
                           mass, kij, "liquid")
        V = evaluate_state(110.0, result.P_Pa, result.y_vapor, m, sigma,
                           epsilon, mass, kij, "vapor")
        residual = log.(x) .+ L.lnphi .-
                   log.(result.y_vapor) .- V.lnphi
        @test maximum(abs.(residual)) < 1.0e-7
        @test isapprox(L.rho_mol_m3, result.rho_liquid_mol_m3; rtol=1.0e-8)
        @test isapprox(V.rho_mol_m3, result.rho_vapor_mol_m3; rtol=1.0e-8)
    end
end

@testset "Input rejection" begin
    @test_throws ArgumentError evaluate_pressure(
        0.0, 100.0, [1.0], [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.2,0.2], [1.0,1.0], [3.7,3.7],
        [150.0,150.0], zeros(2,2))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [-0.1,1.1], [1.0,1.0], [3.7,3.7],
        [150.0,150.0], zeros(2,2))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5,0.5], [1.0,1.0], [3.7,3.7],
        [150.0,150.0], [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], [1.0], [3.7], [150.0],
        [16.0], zeros(1,1), "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 100000.0, [1.0], [1.0], [3.7], [150.0],
        [16.0], zeros(1,1), "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], [1.0,2.0], [3.7], [150.0], zeros(1,1))
end