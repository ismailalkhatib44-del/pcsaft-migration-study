using Test
using TitanPCSAFT

const PARAMETERS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

# T, P in bar, component indices, x1, kij; rho, Z, Ares, Hres, Sres.
# These reference values are rounded measurements from the frozen packet.
const REFERENCES = [
    (298.15, 10., 1, 0, 1., 0., 404.64, .9969, -7.9182, -68.22, -.1768),
    (298.15, 100., 1, 0, 1., 0., 4062.73, .9929, -50.5755, -608.18, -1.8113),
    (298.15, 10., 2, 0, 1., 0., 411.07, .9813, -46.8815, -163.74, -.2367),
    (298.15, 100., 2, 0, 1., 0., 4815.90, .8376, -478.8895, -1693.05, -2.7223),
    (423.15, 10., 3, 0, 1., 0., 301.06, .9441, -199.8159, -615.21, -.5170),
    (423.15, 100., 3, 0, 1., 0., 5864.61, .4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 10., 4, 0, 1., 0., 243.31, .9018, -462.6493, -1444.48, -.9745),
    (548.15, 100., 4, 0, 1., 0., 4475.52, .4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 20., 1, 2, .50, .03, 822.09, .9814, -47.8709, -216.35, -.4103),
    (298.15, 80., 1, 2, .25, .03, 3561.67, .9061, -269.2326, -1067.81, -1.8976),
    (298.15, 80., 1, 2, .50, .03, 3431.49, .9405, -177.2957, -837.18, -1.7182),
    (298.15, 80., 1, 2, .75, .03, 3333.73, .9680, -103.8937, -651.16, -1.5698),
    (423.15, 20., 2, 3, .50, 0., 596.37, .9532, -169.1060, -580.44, -.5830),
    (423.15, 80., 2, 3, .25, 0., 3259.66, .6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 80., 2, 3, .50, 0., 2751.76, .8263, -706.2933, -2441.60, -2.6569),
    (423.15, 80., 2, 3, .75, 0., 2483.84, .9155, -339.8320, -1374.14, -1.7414),
    (548.15, 20., 3, 4, .50, 0., 491.64, .8926, -512.7661, -1676.75, -1.2304),
    (548.15, 80., 3, 4, .25, 0., 3525.82, .4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 80., 3, 4, .50, 0., 2820.63, .6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 80., 3, 4, .75, 0., 2363.49, .7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Supplied public states" begin
    for row in REFERENCES
        T, Pbar, i, j, x1, k, rho, Z, A, H, S = row
        indices = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1 - x1]
        m = [PARAMETERS[q].m for q in indices]
        sigma = [PARAMETERS[q].sigma for q in indices]
        epsilon = [PARAMETERS[q].epsilon for q in indices]
        mass = [PARAMETERS[q].mass for q in indices]
        kij = j == 0 ? zeros(1, 1) : [0.0 k; k 0.0]
        P = Pbar * 1e5
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=4e-4, atol=.02)
        @test isapprox(s.Z, Z; atol=1.5e-4)
        @test isapprox(s.Ares_J_mol, A; rtol=3e-3, atol=.08)
        @test isapprox(s.Hres_J_mol, H; rtol=3e-3, atol=.12)
        @test isapprox(s.Sres_J_mol_K, S; rtol=5e-3, atol=.002)
        p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test p.converged
        @test isapprox(p.P_Pa, P; rtol=1e-8)
        @test isapprox(s.Z, P / (s.rho_mol_m3 * R * T); rtol=1e-8)
        @test isapprox(s.Hres_J_mol,
                       s.Ares_J_mol + T * s.Sres_J_mol_K + R*T*(s.Z - 1);
                       atol=1e-9)
    end
end

@testset "Thermodynamic identities and permutation" begin
    T = 310.0
    P = 6e6
    x = [.37, .63]
    m = [1.2414, 1.]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 .03; .03 0.0]
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    rho = s.rho_mol_m3
    dt = T * 1e-5
    ap = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    am = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(-(ap-am)/(2dt), s.Sres_J_mol_K; rtol=2e-7, atol=1e-7)
    dr = rho * 1e-5
    ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, kij).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(1 + rho*(ap-am)/(2dr*R*T), s.Z; rtol=2e-8)
    rev = [2, 1]
    r = evaluate_state(T, P, x[rev], m[rev], sigma[rev], epsilon[rev],
                       mass[rev], kij[rev, rev], "stable")
    @test isapprox(s.rho_mol_m3, r.rho_mol_m3; rtol=1e-10)
    @test isapprox(s.lnphi, r.lnphi[rev]; rtol=1e-9, atol=1e-11)
    @test isapprox(s.rho_kg_m3, rho * sum(x .* mass)/1000; rtol=1e-13)
end

@testset "Hard spheres, dilute limit, and validation" begin
    eta = .20
    sigma = 3.5
    d = .88 * sigma
    rho = eta / ((pi/6) * AVOGADRO * 1e-30 * d^3)
    p = evaluate_pressure(300., rho, [1.], [1.], [sigma], [0.], zeros(1,1))
    @test isapprox(p.Z, (1+eta+eta^2-eta^3)/(1-eta)^3; rtol=1e-12)
    @test isapprox(p.Ares_J_mol/(R*300),
                   eta*(4-3eta)/(1-eta)^2; rtol=1e-12)
    p0 = evaluate_pressure(300., 0., [1.], [1.], [sigma], [150.], zeros(1,1))
    @test p0.P_Pa == 0 && p0.Z == 1 && p0.Ares_J_mol == 0
    dilute = evaluate_state(300., .01, [1.], [1.], [3.7039], [150.030],
                            [16.0425], zeros(1,1), "vapor")
    @test abs(dilute.Z - 1) < 1e-7
    @test maximum(abs.(dilute.lnphi)) < 1e-7
    @test_throws ArgumentError evaluate_pressure(0., 1., [1.], [1.], [3.], [100.], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300., 1., [.5], [1.], [3.], [100.], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300., -1., [1.], [1.], [3.], [100.], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300., 1., [.5,.5], [1.,1.],
                                                 [3.,3.], [100.,100.],
                                                 [0. .1; .2 0.])
    @test_throws ArgumentError evaluate_state(300., 0., [1.], [1.], [3.],
                                              [100.], [20.], zeros(1,1), "stable")
end

@testset "Titan binary bubble equilibrium" begin
    T = 110.
    x = [.20, .80]
    m = [1.2414, 1.]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 .03; .03 0.0]
    b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0
        @test isapprox(sum(b.y_vapor), 1.; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x, m, sigma, epsilon, kij)
        pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor, m, sigma, epsilon, kij)
        @test isapprox(pl.P_Pa, b.P_Pa; rtol=2e-8)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol=2e-8)
        @test pl.mechanically_stable && pv.mechanically_stable
        @test maximum(abs.(b.log_fugacity_residual)) < 1e-8
    end
end