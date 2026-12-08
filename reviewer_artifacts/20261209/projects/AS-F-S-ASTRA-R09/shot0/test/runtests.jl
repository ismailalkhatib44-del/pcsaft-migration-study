using Test
using PCSAFT

const PARAMETERS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

function inputs(indices)
    pp = PARAMETERS[indices]
    return ([p.m for p in pp], [p.sigma for p in pp],
            [p.epsilon for p in pp], [p.mass for p in pp])
end

# Supplied rounded public values, used only in this test file.
const PUBLIC = [
    (298.15, 1.0e6, [1], [1.0], 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1.0e7, [1], [1.0], 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1.0e6, [2], [1.0], 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1.0e7, [2], [1.0], 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1.0e6, [3], [1.0], 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1.0e7, [3], [1.0], 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1.0e6, [4], [1.0], 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1.0e7, [4], [1.0], 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2.0e6, [1,2], [0.5,0.5], 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8.0e6, [1,2], [0.25,0.75], 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8.0e6, [1,2], [0.5,0.5], 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8.0e6, [1,2], [0.75,0.25], 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2.0e6, [2,3], [0.5,0.5], 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8.0e6, [2,3], [0.25,0.75], 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8.0e6, [2,3], [0.5,0.5], 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8.0e6, [2,3], [0.75,0.25], 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2.0e6, [3,4], [0.5,0.5], 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8.0e6, [3,4], [0.25,0.75], 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8.0e6, [3,4], [0.5,0.5], 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8.0e6, [3,4], [0.75,0.25], 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Rounded public reference states" begin
    for row in PUBLIC
        T, P, indices, x, k, rho, z, ar, hr, sr = row
        m, sigma, epsilon, mass = inputs(indices)
        kij = length(x) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=3.0e-3, atol=0.02)
        @test isapprox(s.Z, z; rtol=3.0e-3, atol=6.0e-5)
        @test isapprox(s.Ares_J_mol, ar; rtol=4.0e-3, atol=0.06)
        @test isapprox(s.Hres_J_mol, hr; rtol=4.0e-3, atol=0.2)
        @test isapprox(s.Sres_J_mol_K, sr; rtol=5.0e-3, atol=0.006)
        if s.converged
            q = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
            @test isapprox(q.P_Pa, P; rtol=3.0e-7)
            @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R*T);
                           atol=2.0e-10, rtol=2.0e-10)
            @test isapprox(s.Hres_J_mol - T*s.Sres_TP_J_mol_K,
                           s.Gres_J_mol; atol=2.0e-8, rtol=2.0e-10)
        end
    end
end

@testset "Limits and independent derivative checks" begin
    m, sigma, epsilon, mass = inputs([2, 3])
    x = [0.35, 0.65]
    kij = [0.0 0.021; 0.021 0.0]
    T, rho = 330.0, 1200.0
    q = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    h = 0.02
    qp = evaluate_pressure(T, rho+h, x, m, sigma, epsilon, kij)
    qm = evaluate_pressure(T, rho-h, x, m, sigma, epsilon, kij)
    zfd = 1.0 + rho*(qp.Ares_J_mol-qm.Ares_J_mol)/(2*h*R*T)
    @test isapprox(q.Z, zfd; atol=2.0e-8, rtol=2.0e-8)
    @test isapprox(q.dP_drho_J_mol, (qp.P_Pa-qm.P_Pa)/(2*h);
                   rtol=2.0e-8, atol=2.0e-5)

    s = evaluate_state(T, q.P_Pa, x, m, sigma, epsilon, mass, kij, "vapor")
    @test s.converged
    if s.converged && isapprox(s.rho_mol_m3, rho; rtol=1.0e-6)
        dt = 0.003
        ap = evaluate_pressure(T+dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
        am = evaluate_pressure(T-dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
        entropy_fd = -(ap-am)/(2*dt)
        @test isapprox(s.Sres_J_mol_K, entropy_fd; atol=2.0e-7, rtol=2.0e-7)
    end

    vacuum = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0

    dilute = evaluate_pressure(T, 1.0e-8, x, m, sigma, epsilon, kij)
    @test abs(dilute.Z-1.0) < 1.0e-10

    reverseq = evaluate_pressure(T, rho, reverse(x), reverse(m),
                                reverse(sigma), reverse(epsilon),
                                kij[[2,1],[2,1]])
    @test isapprox(q.P_Pa, reverseq.P_Pa; rtol=2.0e-13)
    @test isapprox(q.Ares_J_mol, reverseq.Ares_J_mol; rtol=2.0e-13)
end

@testset "Input rejection" begin
    m, sigma, epsilon, mass = inputs([2])
    k = zeros(1,1)
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5], m, sigma, epsilon, k)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 100.0, [1.0], [1.0,2.0], sigma, epsilon, k)
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m, sigma, epsilon, mass, k, "unknown")
end

@testset "Vapor-liquid closure" begin
    m, sigma, epsilon, mass = inputs([2])
    b = bubble_point(150.0, [1.0], m, sigma, epsilon, mass, zeros(1,1))
    @test b.converged
    if b.converged
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(150.0, b.P_Pa, [1.0], m, sigma, epsilon, mass,
                           zeros(1,1), "liquid")
        v = evaluate_state(150.0, b.P_Pa, [1.0], m, sigma, epsilon, mass,
                           zeros(1,1), "vapor")
        @test l.converged && v.converged
        @test isapprox(l.lnphi[1], v.lnphi[1]; atol=2.0e-6)
    end

    m, sigma, epsilon, mass = inputs([3,4])
    x = [0.5,0.5]
    kij = zeros(2,2)
    b = bubble_point(300.0, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(300.0, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(300.0, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, kij, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) + l.lnphi -
                           log.(b.y_vapor) - v.lnphi)) < 3.0e-6
    end
end