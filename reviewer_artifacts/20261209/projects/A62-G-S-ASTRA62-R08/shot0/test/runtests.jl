using Test
using ChainSAFT

const gasR = 8.31446261815324

const parameters = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function inputs(ids, k)
    p = [parameters[i] for i in ids]
    m = [v.m for v in p]
    s = [v.sigma for v in p]
    e = [v.epsilon for v in p]
    mass = [v.mass for v in p]
    K = zeros(length(ids), length(ids))
    if length(ids) == 2
        K[1,2] = K[2,1] = k
    end
    (m, s, e, mass, K)
end

# Rounded public values, used only as regression tests.
# Columns are T, P in bar, first mole fraction, component indices,
# interaction parameter, density, Z, Ares, Hres and Sres(T,V).
const reference = (
    (298.15, 10, 1.0, (1,), 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 100, 1.0, (1,), 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 10, 1.0, (2,), 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 100, 1.0, (2,), 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 10, 1.0, (3,), 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 100, 1.0, (3,), 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 10, 1.0, (4,), 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 100, 1.0, (4,), 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 20, 0.50, (1,2), 0.030, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 80, 0.25, (1,2), 0.030, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 80, 0.50, (1,2), 0.030, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 80, 0.75, (1,2), 0.030, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 20, 0.50, (2,3), 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 80, 0.25, (2,3), 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 80, 0.50, (2,3), 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 80, 0.75, (2,3), 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 20, 0.50, (3,4), 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 80, 0.25, (3,4), 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 80, 0.50, (3,4), 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 80, 0.75, (3,4), 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
)

@testset "Public homogeneous states" begin
    for row in reference
        T, bar, x1, ids, k, rho, Z, A, H, S = row
        m, s, e, mass, K = inputs(ids, k)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0-x1]
        P = bar*1.0e5
        a = evaluate_state(T, P, x, m, s, e, mass, K, "stable")
        @test a.converged
        @test isapprox(a.rho_mol_m3, rho; rtol=1.0e-4, atol=0.02)
        @test isapprox(a.Z, Z; atol=1.0e-4)
        @test isapprox(a.Ares_J_mol, A; rtol=3.0e-4, atol=0.02)
        @test isapprox(a.Hres_J_mol, H; rtol=3.0e-4, atol=0.04)
        @test isapprox(a.Sres_J_mol_K, S; rtol=3.0e-4, atol=0.0005)

        p = evaluate_pressure(T, a.rho_mol_m3, x, m, s, e, K)
        @test isapprox(p.P_Pa, P; rtol=1.0e-10)
        @test isapprox(p.Ares_J_mol, a.Ares_J_mol; rtol=1.0e-11)
        @test isapprox(a.Gres_J_mol,
                       gasR*T*sum(x .* a.lnphi); atol=1.0e-8)
        @test isapprox(a.Hres_J_mol-T*a.Sres_TP_J_mol_K,
                       a.Gres_J_mol; atol=1.0e-8)
        @test isapprox(a.Ures_J_mol-T*a.Sres_J_mol_K,
                       a.Ares_J_mol; atol=1.0e-8)
    end
end

@testset "Thermodynamic derivatives and permutation" begin
    m, s, e, mass, K = inputs((1,2), 0.03)
    x = [0.37, 0.63]
    T = 275.0
    rho = 2500.0
    p = evaluate_pressure(T, rho, x, m, s, e, K)
    h = 1.0e-4*rho
    pp = evaluate_pressure(T, rho+h, x, m, s, e, K)
    pm = evaluate_pressure(T, rho-h, x, m, s, e, K)
    @test isapprox((pp.P_Pa-pm.P_Pa)/(2*h), p.dP_drho; rtol=1.0e-7)
    @test isapprox(1.0+rho*(pp.Ares_J_mol-pm.Ares_J_mol)/(2*h*gasR*T),
                   p.Z; rtol=1.0e-7)

    a = evaluate_state(T, p.P_Pa, x, m, s, e, mass, K, "stable")
    dt = 0.01
    hot = evaluate_pressure(T+dt, rho, x, m, s, e, K)
    cold = evaluate_pressure(T-dt, rho, x, m, s, e, K)
    @test isapprox(-(hot.Ares_J_mol-cold.Ares_J_mol)/(2*dt),
                   a.Sres_J_mol_K; rtol=1.0e-6)

    b = evaluate_state(T, p.P_Pa, reverse(x), reverse(m), reverse(s),
                       reverse(e), reverse(mass), K[2:-1:1,2:-1:1], "stable")
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-11)
    @test all(isapprox.(a.lnphi, reverse(b.lnphi); atol=1.0e-10))
end

@testset "Phase roots and bubble equilibrium" begin
    m, s, e, mass, K = inputs((3,4), 0.0)
    x = [0.4, 0.6]
    T = 300.0
    b = bubble_point(T, x, m, s, e, mass, K)
    @test b.converged
    if b.converged
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-13)
        @test b.y_vapor[1] > x[1]
        l = evaluate_state(T, b.P_Pa, x, m, s, e, mass, K, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, s, e, mass, K, "vapor")
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-7)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-7)
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                          log.(b.y_vapor) .- v.lnphi)) < 1.0e-7
    end

    pure = bubble_point(T, [1.0,0.0], m, s, e, mass, K)
    @test pure.converged
    if pure.converged
        @test pure.y_vapor == [1.0,0.0]
        @test pure.rho_liquid_mol_m3 > pure.rho_vapor_mol_m3
    end
end

@testset "Input validation" begin
    m, s, e, mass, K = inputs((1,2), 0.03)
    x = [0.5,0.5]
    @test_throws ArgumentError evaluate_pressure(-1.0, 100.0, x, m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.1,0.1], m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [-0.1,1.1], m, s, e, K)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 100.0, x, m, [3.0], e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, m, s, e, [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, s, e, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, s, e, mass, K, "unknown")
end