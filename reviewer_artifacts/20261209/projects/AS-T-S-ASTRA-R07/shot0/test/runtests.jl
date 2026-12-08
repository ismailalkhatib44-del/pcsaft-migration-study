using Test
using TitanPCSAFT

const RTEST = 8.31446261815324
const PARAMETERS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

# T, P, component indices, x1, kij, rho, Ares, Hres, Sres(T,rho).
# Rounded public values are validation data, never used by the implementation.
const PUBLIC = [
    (298.15, 1e6, (1,), 1.0, 0.0, 404.64, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, (1,), 1.0, 0.0, 4062.73, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, (2,), 1.0, 0.0, 411.07, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, (2,), 1.0, 0.0, 4815.90, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, (3,), 1.0, 0.0, 301.06, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, (3,), 1.0, 0.0, 5864.61, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, (4,), 1.0, 0.0, 243.31, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, (4,), 1.0, 0.0, 4475.52, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, (1,2), 0.50, 0.03, 822.09, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, (1,2), 0.25, 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, (1,2), 0.50, 0.03, 3431.49, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, (1,2), 0.75, 0.03, 3333.73, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, (2,3), 0.50, 0.0, 596.37, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, (2,3), 0.25, 0.0, 3259.66, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, (2,3), 0.50, 0.0, 2751.76, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, (2,3), 0.75, 0.0, 2483.84, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, (3,4), 0.50, 0.0, 491.64, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, (3,4), 0.25, 0.0, 3525.82, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, (3,4), 0.50, 0.0, 2820.63, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, (3,4), 0.75, 0.0, 2363.49, -1472.5881, -5068.77, -4.4211)
]

function parameters(ids)
    return ([PARAMETERS[i].m for i in ids],
            [PARAMETERS[i].sigma for i in ids],
            [PARAMETERS[i].epsilon for i in ids],
            [PARAMETERS[i].mass for i in ids])
end

@testset "Supplied public states and pressure reconstruction" begin
    for row in PUBLIC
        T, P, ids, x1, interaction, rho, A, H, S = row
        m, sigma, epsilon, mass = parameters(ids)
        n = length(ids)
        x = n == 1 ? [1.0] : [x1, 1-x1]
        k = zeros(n, n)
        if n == 2
            k[1,2] = k[2,1] = interaction
        end
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=5e-4, atol=0.02)
        @test isapprox(s.Ares_J_mol, A; rtol=2e-3, atol=0.05)
        @test isapprox(s.Hres_J_mol, H; rtol=2e-3, atol=0.1)
        @test isapprox(s.Sres_J_mol_K, S; rtol=2e-3, atol=0.002)
        q = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
        @test isapprox(q.P_Pa, P; rtol=3e-8, atol=1e-5)
        @test isapprox(s.Z, P/(s.rho_mol_m3*RTEST*T); rtol=3e-8)
        @test isapprox(s.Hres_J_mol,
            s.Ares_J_mol + T*s.Sres_J_mol_K + RTEST*T*(s.Z-1);
            rtol=1e-11, atol=1e-9)
        @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol/(RTEST*T);
                       rtol=1e-10, atol=1e-11)
    end
end

@testset "Independent temperature and density differences" begin
    m, sigma, epsilon, mass = parameters((2,3))
    x = [0.35, 0.65]
    k = zeros(2,2)
    T = 423.15
    rho = 2700.0
    h = 0.01
    base = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    s = evaluate_state(T, base.P_Pa, x, m, sigma, epsilon, mass, k, "stable")
    @test isapprox(s.rho_mol_m3, rho; rtol=1e-7)
    am = evaluate_pressure(T-h, rho, x, m, sigma, epsilon, k).Ares_J_mol /
         (RTEST*(T-h))
    ap = evaluate_pressure(T+h, rho, x, m, sigma, epsilon, k).Ares_J_mol /
         (RTEST*(T+h))
    expectedH = RTEST*T*(-T*(ap-am)/(2h) + base.Z-1)
    @test isapprox(s.Hres_J_mol, expectedH; rtol=1e-6)
    dr = rho*1e-5
    aminus = evaluate_pressure(T, rho-dr, x, m, sigma, epsilon, k).Ares_J_mol
    aplus = evaluate_pressure(T, rho+dr, x, m, sigma, epsilon, k).Ares_J_mol
    @test isapprox(base.Z, 1+rho*(aplus-aminus)/(2dr*RTEST*T); rtol=1e-7)
end

@testset "Limits, permutation, and invalid inputs" begin
    m, sigma, epsilon, mass = parameters((1,2))
    k = [0.0 0.03; 0.03 0.0]
    x = [0.3, 0.7]
    original = copy(x)
    s = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mass, k, "stable")
    t = evaluate_state(298.15, 8e6, reverse(x), reverse(m), reverse(sigma),
                       reverse(epsilon), reverse(mass), k[[2,1],[2,1]], "stable")
    @test x == original
    @test isapprox(s.rho_mol_m3, t.rho_mol_m3; rtol=1e-10)
    @test isapprox(s.lnphi, reverse(t.lnphi); rtol=1e-9, atol=1e-10)
    z = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, k)
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
    dilute = evaluate_state(300.0, 0.01, x, m, sigma, epsilon, mass, k, "vapor")
    @test abs(dilute.Z-1) < 1e-8
    @test maximum(abs, dilute.lnphi) < 1e-8
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.2,0.2],
                                                  m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, m, sigma,
                                                  epsilon, [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0, -1.0, x, m, sigma,
                                                epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, sigma,
                                                epsilon, mass, k, "unknown")
end

@testset "Cryogenic branches and bubble equilibrium" begin
    m, sigma, epsilon, mass = parameters((1,2))
    k = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    l = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, k, "liquid")
    v = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, k, "vapor")
    @test l.rho_mol_m3 > 10*v.rho_mol_m3
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, k)
    @test b.converged
    @test b.P_Pa > 0
    @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
    @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
    ls = evaluate_state(110.0, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
    vs = evaluate_state(110.0, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, k, "vapor")
    @test maximum(abs, log.(x) .+ ls.lnphi .-
                       log.(b.y_vapor) .- vs.lnphi) < 2e-6
    @test isapprox(ls.rho_mol_m3, b.rho_liquid_mol_m3; rtol=2e-5)
    @test isapprox(vs.rho_mol_m3, b.rho_vapor_mol_m3; rtol=2e-5)
end