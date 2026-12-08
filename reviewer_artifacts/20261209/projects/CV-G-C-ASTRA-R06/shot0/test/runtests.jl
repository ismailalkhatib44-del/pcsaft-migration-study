using Test
using PCSAFT

# Supplied public component parameters. These are test fixtures only.
const COMPONENTS = [
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770)
]

function parameters(ids, interaction=0.0)
    mass = [COMPONENTS[i][1] for i in ids]
    m = [COMPONENTS[i][2] for i in ids]
    sigma = [COMPONENTS[i][3] for i in ids]
    epsilon = [COMPONENTS[i][4] for i in ids]
    kij = zeros(length(ids), length(ids))
    if length(ids) == 2
        kij[1, 2] = kij[2, 1] = interaction
    end
    return m, sigma, epsilon, mass, kij
end

# Expected tuple: molar density, total Z, Ares, Hres, Sres(T,rho).
const PUBLIC_CASES = [
    ([1], 298.15, 1.0e6, [1.0], 0.0,
     (404.64, 0.9969, -7.9182, -68.22, -0.1768)),
    ([1], 298.15, 1.0e7, [1.0], 0.0,
     (4062.73, 0.9929, -50.5755, -608.18, -1.8113)),
    ([2], 298.15, 1.0e6, [1.0], 0.0,
     (411.07, 0.9813, -46.8815, -163.74, -0.2367)),
    ([2], 298.15, 1.0e7, [1.0], 0.0,
     (4815.90, 0.8376, -478.8895, -1693.05, -2.7223)),
    ([3], 423.15, 1.0e6, [1.0], 0.0,
     (301.06, 0.9441, -199.8159, -615.21, -0.5170)),
    ([3], 423.15, 1.0e7, [1.0], 0.0,
     (5864.61, 0.4847, -2836.5004, -8681.56, -9.5284)),
    ([4], 548.15, 1.0e6, [1.0], 0.0,
     (243.31, 0.9018, -462.6493, -1444.48, -0.9745)),
    ([4], 548.15, 1.0e7, [1.0], 0.0,
     (4475.52, 0.4903, -5208.2323, -17111.90, -17.4778)),
    ([1, 2], 298.15, 2.0e6, [0.5, 0.5], 0.03,
     (822.09, 0.9814, -47.8709, -216.35, -0.4103)),
    ([1, 2], 298.15, 8.0e6, [0.25, 0.75], 0.03,
     (3561.67, 0.9061, -269.2326, -1067.81, -1.8976)),
    ([1, 2], 298.15, 8.0e6, [0.5, 0.5], 0.03,
     (3431.49, 0.9405, -177.2957, -837.18, -1.7182)),
    ([1, 2], 298.15, 8.0e6, [0.75, 0.25], 0.03,
     (3333.73, 0.9680, -103.8937, -651.16, -1.5698)),
    ([2, 3], 423.15, 2.0e6, [0.5, 0.5], 0.0,
     (596.37, 0.9532, -169.1060, -580.44, -0.5830)),
    ([2, 3], 423.15, 8.0e6, [0.25, 0.75], 0.0,
     (3259.66, 0.6976, -1287.0971, -4100.81, -4.1349)),
    ([2, 3], 423.15, 8.0e6, [0.5, 0.5], 0.0,
     (2751.76, 0.8263, -706.2933, -2441.60, -2.6569)),
    ([2, 3], 423.15, 8.0e6, [0.75, 0.25], 0.0,
     (2483.84, 0.9155, -339.8320, -1374.14, -1.7414)),
    ([3, 4], 548.15, 2.0e6, [0.5, 0.5], 0.0,
     (491.64, 0.8926, -512.7661, -1676.75, -1.2304)),
    ([3, 4], 548.15, 8.0e6, [0.25, 0.75], 0.0,
     (3525.82, 0.4978, -3623.4371, -11748.81, -10.6481)),
    ([3, 4], 548.15, 8.0e6, [0.5, 0.5], 0.0,
     (2820.63, 0.6223, -2363.0848, -7785.79, -6.7525)),
    ([3, 4], 548.15, 8.0e6, [0.75, 0.25], 0.0,
     (2363.49, 0.7427, -1472.5881, -5068.77, -4.4211))
]

@testset "Supplied rounded public states" begin
    for (ids, T, P, x, interaction, expected) in PUBLIC_CASES
        m, sigma, epsilon, mass, kij = parameters(ids, interaction)
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, expected[1]; rtol=5e-4, atol=0.03)
            @test isapprox(s.Z, expected[2]; rtol=5e-4, atol=1e-4)
            @test isapprox(s.Ares_J_mol, expected[3]; rtol=5e-4, atol=0.05)
            @test isapprox(s.Hres_J_mol, expected[4]; rtol=5e-4, atol=0.15)
            @test isapprox(s.Sres_J_mol_K, expected[5]; rtol=5e-4, atol=0.003)
            p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
            @test p.converged
            @test isapprox(p.P_Pa, P; rtol=1e-8, atol=1e-5)
            @test isapprox(s.Z, P / (s.rho_mol_m3 * R * T); rtol=1e-8)
            @test isapprox(s.Gres_J_mol,
                           s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
                           rtol=1e-10, atol=1e-8)
            @test isapprox(s.Gres_J_mol, R * T * sum(x .* s.lnphi);
                           rtol=1e-10, atol=1e-8)
        end
    end
end

@testset "Independent thermodynamic differentiation" begin
    m, sigma, epsilon, mass, kij = parameters([1, 2], 0.03)
    T, P, x = 298.15, 8e6, [0.5, 0.5]
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        dr = rho * 1e-5
        plus = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, kij)
        minus = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, kij)
        dAdr = (plus.Ares_J_mol - minus.Ares_J_mol) / (2dr)
        @test isapprox(rho * R * T + rho^2 * dAdr, P; rtol=2e-7)

        dt = T * 1e-5
        plusT = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, kij)
        minusT = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, kij)
        entropy = -(plusT.Ares_J_mol - minusT.Ares_J_mol) / (2dt)
        @test isapprox(entropy, s.Sres_J_mol_K; rtol=2e-7, atol=1e-7)

        # Differentiate total residual Helmholtz energy with respect to
        # component mole number at fixed physical volume.
        volume = 1.0 / rho
        dn = 1e-5
        for i in 1:2
            np, nm = copy(x), copy(x)
            np[i] += dn
            nm[i] -= dn
            ntp, ntm = sum(np), sum(nm)
            ap = evaluate_pressure(T, ntp / volume, np ./ ntp,
                                   m, sigma, epsilon, kij).Ares_J_mol * ntp
            am = evaluate_pressure(T, ntm / volume, nm ./ ntm,
                                   m, sigma, epsilon, kij).Ares_J_mol * ntm
            mu = (ap - am) / (2dn)
            @test isapprox(mu, R * T * (s.lnphi[i] + log(s.Z));
                           rtol=2e-7, atol=1e-5)
        end

        # Component permutation must preserve bulk properties.
        rev = [2, 1]
        sr = evaluate_state(T, P, x[rev], m[rev], sigma[rev], epsilon[rev],
                            mass[rev], kij[rev, rev], "stable")
        @test sr.converged
        @test isapprox(sr.rho_mol_m3, rho; rtol=1e-10)
        @test isapprox(sr.lnphi[rev], s.lnphi; rtol=1e-9, atol=1e-10)
    end
end

@testset "Ideal limit and validation" begin
    m, sigma, epsilon, mass, kij = parameters([2])
    z = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, kij)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0

    @test_throws ArgumentError evaluate_pressure(
        0.0, 1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [0.8], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], m, sigma, epsilon, mass, kij, "unknown")
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 1.0, [0.5, 0.5], m, sigma, epsilon, kij)

    m2, s2, e2, mass2, k2 = parameters([1, 2], 0.03)
    k2[2, 1] = 0.02
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5, 0.5], m2, s2, e2, k2)
end

@testset "Pure and binary coexistence" begin
    m, sigma, epsilon, mass, kij = parameters([2])
    sat = bubble_point(150.0, [1.0], m, sigma, epsilon, mass, kij)
    @test sat.converged
    if sat.converged
        @test sat.rho_liquid_mol_m3 > sat.rho_vapor_mol_m3
        @test maximum(abs.(sat.log_fugacity_residual)) < 1e-8
        below = evaluate_state(150.0, 0.95 * sat.P_Pa, [1.0],
                               m, sigma, epsilon, mass, kij, "stable")
        above = evaluate_state(150.0, 1.05 * sat.P_Pa, [1.0],
                               m, sigma, epsilon, mass, kij, "stable")
        @test below.converged && above.converged
        @test below.rho_mol_m3 < above.rho_mol_m3
    end

    m, sigma, epsilon, mass, kij = parameters([2, 3])
    x = [0.3, 0.7]
    b = bubble_point(200.0, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test maximum(abs.(b.log_fugacity_residual)) < 1e-8
        liquid = evaluate_pressure(200.0, b.rho_liquid_mol_m3, x,
                                   m, sigma, epsilon, kij)
        vapor = evaluate_pressure(200.0, b.rho_vapor_mol_m3, b.y_vapor,
                                  m, sigma, epsilon, kij)
        @test isapprox(liquid.P_Pa, b.P_Pa; rtol=1e-8, atol=1e-5)
        @test isapprox(vapor.P_Pa, b.P_Pa; rtol=1e-8, atol=1e-5)
    end
end