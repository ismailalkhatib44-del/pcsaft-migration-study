using Test
using TitanPCSAFT

# Public values are validation fixtures, never EOS lookup data.
const COMPONENTS = [
    (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
]

function parameters(indices)
    components = COMPONENTS[indices]
    m = [c.m for c in components]
    sigma = [c.sigma for c in components]
    epsilon = [c.epsilon for c in components]
    mass = [c.mass for c in components]
    kij = zeros(length(indices), length(indices))
    if indices == [1, 2]
        kij[1, 2] = kij[2, 1] = 0.03
    end
    m, sigma, epsilon, mass, kij
end

const CASES = [
    (298.15, 1.0e6, [1.0], [1]),
    (298.15, 1.0e7, [1.0], [1]),
    (298.15, 1.0e6, [1.0], [2]),
    (298.15, 1.0e7, [1.0], [2]),
    (423.15, 1.0e6, [1.0], [3]),
    (423.15, 1.0e7, [1.0], [3]),
    (548.15, 1.0e6, [1.0], [4]),
    (548.15, 1.0e7, [1.0], [4]),
    (298.15, 2.0e6, [0.50, 0.50], [1, 2]),
    (298.15, 8.0e6, [0.25, 0.75], [1, 2]),
    (298.15, 8.0e6, [0.50, 0.50], [1, 2]),
    (298.15, 8.0e6, [0.75, 0.25], [1, 2]),
    (423.15, 2.0e6, [0.50, 0.50], [2, 3]),
    (423.15, 8.0e6, [0.25, 0.75], [2, 3]),
    (423.15, 8.0e6, [0.50, 0.50], [2, 3]),
    (423.15, 8.0e6, [0.75, 0.25], [2, 3]),
    (548.15, 2.0e6, [0.50, 0.50], [3, 4]),
    (548.15, 8.0e6, [0.25, 0.75], [3, 4]),
    (548.15, 8.0e6, [0.50, 0.50], [3, 4]),
    (548.15, 8.0e6, [0.75, 0.25], [3, 4])
]

# Columns: molar density, Z, Ares, Hres, Sres.
const REFERENCE = [
    404.64  0.9969     -7.9182    -68.22   -0.1768
    4062.73 0.9929    -50.5755   -608.18   -1.8113
    411.07  0.9813    -46.8815   -163.74   -0.2367
    4815.90 0.8376   -478.8895  -1693.05   -2.7223
    301.06  0.9441   -199.8159   -615.21   -0.5170
    5864.61 0.4847  -2836.5004  -8681.56   -9.5284
    243.31  0.9018   -462.6493  -1444.48   -0.9745
    4475.52 0.4903  -5208.2323 -17111.90  -17.4778
    822.09  0.9814    -47.8709   -216.35   -0.4103
    3561.67 0.9061   -269.2326  -1067.81   -1.8976
    3431.49 0.9405   -177.2957   -837.18   -1.7182
    3333.73 0.9680   -103.8937   -651.16   -1.5698
    596.37  0.9532   -169.1060   -580.44   -0.5830
    3259.66 0.6976  -1287.0971  -4100.81   -4.1349
    2751.76 0.8263   -706.2933  -2441.60   -2.6569
    2483.84 0.9155   -339.8320  -1374.14   -1.7414
    491.64  0.8926   -512.7661  -1676.75   -1.2304
    3525.82 0.4978  -3623.4371 -11748.81  -10.6481
    2820.63 0.6223  -2363.0848  -7785.79   -6.7525
    2363.49 0.7427  -1472.5881  -5068.77   -4.4211
]

@testset "Supplied public reference states" begin
    for (i, case) in enumerate(CASES)
        T, P, x, indices = case
        m, sigma, epsilon, mass, kij = parameters(indices)
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, REFERENCE[i, 1]; rtol=1.0e-3)
        @test isapprox(s.Z, REFERENCE[i, 2]; atol=3.0e-4)
        @test isapprox(s.Ares_J_mol, REFERENCE[i, 3]; rtol=2.0e-3, atol=0.15)
        @test isapprox(s.Hres_J_mol, REFERENCE[i, 4]; rtol=2.0e-3, atol=0.2)
        @test isapprox(s.Sres_J_mol_K, REFERENCE[i, 5]; rtol=4.0e-3, atol=0.003)
        fixed = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=3.0e-8, atol=1.0e-4)
        @test isapprox(fixed.Z, s.Z; rtol=3.0e-8)
        @test isapprox(s.Hres_J_mol,
                       s.Ares_J_mol + T * s.Sres_J_mol_K +
                       R * T * (s.Z - 1.0); atol=1.0e-8)
    end
end

@testset "Thermodynamic derivatives" begin
    m, sigma, epsilon, mass, kij = parameters([1, 2])
    T, P, x = 298.15, 2.0e6, [0.2, 0.8]
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    rho = s.rho_mol_m3
    h = rho * 1.0e-4
    lower = evaluate_pressure(T, rho - h, x, m, sigma, epsilon, kij)
    upper = evaluate_pressure(T, rho + h, x, m, sigma, epsilon, kij)
    derivative = (upper.Ares_J_mol - lower.Ares_J_mol) / (2.0 * h)
    @test isapprox(s.Z, 1.0 + rho * derivative / (R * T); atol=1.0e-7)

    ht = T * 1.0e-4
    alower = evaluate_pressure(T - ht, rho, x, m, sigma, epsilon, kij)
    aupper = evaluate_pressure(T + ht, rho, x, m, sigma, epsilon, kij)
    entropy = -(aupper.Ares_J_mol - alower.Ares_J_mol) / (2.0 * ht)
    @test isapprox(s.Sres_J_mol_K, entropy; atol=1.0e-6)

    # N=1 mol, V=1/rho. Perturb each particle amount at constant T,V.
    volume = 1.0 / rho
    step = 1.0e-5
    for i in 1:2
        amounts_minus = copy(x)
        amounts_plus = copy(x)
        amounts_minus[i] -= step
        amounts_plus[i] += step
        nm, np = sum(amounts_minus), sum(amounts_plus)
        fm = evaluate_pressure(T, nm / volume, amounts_minus ./ nm,
                               m, sigma, epsilon, kij)
        fp = evaluate_pressure(T, np / volume, amounts_plus ./ np,
                               m, sigma, epsilon, kij)
        mu = (np * fp.Ares_J_mol - nm * fm.Ares_J_mol) / (2.0 * step * R * T)
        @test isapprox(mu, s.lnphi[i] + log(s.Z); atol=1.0e-7)
    end
end

@testset "Bubble equilibrium and pure endpoint" begin
    m, sigma, epsilon, mass, kij = parameters([1, 2])
    x = [0.2, 0.8]
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.0, b.P_Pa, x, m, sigma, epsilon,
                           mass, kij, "liquid")
        v = evaluate_state(110.0, b.P_Pa, b.y_vapor, m, sigma, epsilon,
                           mass, kij, "vapor")
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(b.y_vapor) .- v.lnphi)) < 2.0e-7
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        l = evaluate_state(110.0, endpoint.P_Pa, [1.0], [m[2]], [sigma[2]],
                           [epsilon[2]], [mass[2]], zeros(1, 1), "liquid")
        v = evaluate_state(110.0, endpoint.P_Pa, [1.0], [m[2]], [sigma[2]],
                           [epsilon[2]], [mass[2]], zeros(1, 1), "vapor")
        @test abs(l.lnphi[1] - v.lnphi[1]) < 2.0e-7
    end
end

@testset "Limits, validation, and input ownership" begin
    m, sigma, epsilon, mass, kij = parameters([1, 2])
    x = [0.2, 0.8]
    xcopy, kcopy = copy(x), copy(kij)
    vacuum = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0
    dilute = evaluate_pressure(300.0, 1.0e-6, x, m, sigma, epsilon, kij)
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
    evaluate_state(300.0, 1.0e5, x, m, sigma, epsilon, mass, kij, "stable")
    @test x == xcopy
    @test kij == kcopy

    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.2, 0.7],
                                                 m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.2, 1.2],
                                                 m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, [1.0],
                                                 sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, sigma,
                                                 epsilon, [0.0 0.03; 0.02 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, sigma, epsilon,
                                              mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, x, m, sigma, epsilon,
                                              mass, kij, "unknown")
end