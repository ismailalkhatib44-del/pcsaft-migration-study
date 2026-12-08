using Test
using ChainSAFT

const RG = 8.31446261815324

# Explicit parameters supplied with the public validation material.
const SEGMENTS = [
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0000, 3.7039, 150.030, 16.0425),
    (2.0020, 3.6184, 208.110, 44.0956),
    (3.0576, 3.7983, 236.770, 86.1754)
]

function parameters(ids, k)
    m = [SEGMENTS[i][1] for i in ids]
    s = [SEGMENTS[i][2] for i in ids]
    e = [SEGMENTS[i][3] for i in ids]
    mass = [SEGMENTS[i][4] for i in ids]
    K = zeros(length(ids), length(ids))
    if length(ids) == 2
        K[1, 2] = k
        K[2, 1] = k
    end
    return m, s, e, mass, K
end

# T, pressure in bar, component indices, x1, kij,
# density, Z, residual Helmholtz energy, enthalpy and entropy.
const PUBLIC_ROWS = [
    (298.15, 10.0, (1,), 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 100.0, (1,), 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 10.0, (2,), 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 100.0, (2,), 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 10.0, (3,), 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 100.0, (3,), 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 10.0, (4,), 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 100.0, (4,), 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 20.0, (1,2), 0.50, 0.030, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 80.0, (1,2), 0.25, 0.030, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 80.0, (1,2), 0.50, 0.030, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 80.0, (1,2), 0.75, 0.030, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 20.0, (2,3), 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 80.0, (2,3), 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 80.0, (2,3), 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 80.0, (2,3), 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 20.0, (3,4), 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 80.0, (3,4), 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 80.0, (3,4), 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 80.0, (3,4), 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public homogeneous states" begin
    for row in PUBLIC_ROWS
        T, pbar, ids, x1, k, density, z, a, h, entropy = row
        m, s, e, mass, K = parameters(ids, k)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        P = pbar * 1.0e5
        state = evaluate_state(T, P, x, m, s, e, mass, K, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, density; rtol=0.001, atol=0.02)
        @test isapprox(state.Z, z; rtol=0.001, atol=0.0001)
        @test isapprox(state.Ares_J_mol, a; rtol=0.002, atol=0.02)
        @test isapprox(state.Hres_J_mol, h; rtol=0.002, atol=0.05)
        @test isapprox(state.Sres_J_mol_K, entropy; rtol=0.002, atol=0.001)
        @test length(state.lnphi) == length(x)

        fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, s, e, K)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=1.0e-9)
        @test isapprox(fixed.Z, state.Z; rtol=1.0e-9)
        @test isapprox(fixed.Ares_J_mol, state.Ares_J_mol; rtol=1.0e-11)
        @test isapprox(state.Hres_J_mol - T * state.Sres_J_mol_K,
                       state.Ares_J_mol + RG * T * (state.Z - 1.0);
                       atol=1.0e-8, rtol=1.0e-10)
        @test isapprox(sum(x .* state.lnphi) * RG * T,
                       state.Gres_J_mol; atol=1.0e-8, rtol=1.0e-10)
    end
end

@testset "Dilute limit and derivative identities" begin
    m, s, e, mass, K = parameters((1, 2), 0.03)
    x = [0.37, 0.63]
    T = 275.0
    rho = 4100.0

    zero_state = evaluate_pressure(T, 0.0, x, m, s, e, K)
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    central = evaluate_pressure(T, rho, x, m, s, e, K)
    dr = rho * 1.0e-5
    plus = evaluate_pressure(T, rho + dr, x, m, s, e, K)
    minus = evaluate_pressure(T, rho - dr, x, m, s, e, K)
    derivative = (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * dr)
    @test isapprox(central.Z, 1.0 + rho * derivative / (RG * T);
                   rtol=1.0e-8)
    @test isapprox(central.dP_drho_J_mol,
                   (plus.P_Pa - minus.P_Pa) / (2.0 * dr); rtol=1.0e-8)

    state = evaluate_state(T, central.P_Pa, x, m, s, e, mass, K, "stable")
    @test state.converged
    dt = 0.002
    warm = evaluate_pressure(T + dt, rho, x, m, s, e, K)
    cold = evaluate_pressure(T - dt, rho, x, m, s, e, K)
    @test isapprox(state.Sres_J_mol_K,
                   -(warm.Ares_J_mol - cold.Ares_J_mol) / (2.0 * dt);
                   rtol=1.0e-7, atol=1.0e-8)

    # Differentiate total residual Helmholtz energy at fixed T and V.
    dn = 1.0e-5
    for i in 1:2
        np = copy(x)
        nm = copy(x)
        np[i] += dn
        nm[i] -= dn
        ap = evaluate_pressure(T, rho * sum(np), np ./ sum(np),
                               m, s, e, K).Ares_J_mol
        am = evaluate_pressure(T, rho * sum(nm), nm ./ sum(nm),
                               m, s, e, K).Ares_J_mol
        mu = (sum(np) * ap - sum(nm) * am) / (2.0 * dn)
        @test isapprox(state.lnphi[i], mu / (RG * T) - log(state.Z);
                       rtol=2.0e-7, atol=1.0e-8)
    end
end

@testset "Component permutation and pure limits" begin
    m, s, e, mass, K = parameters((1, 2), 0.03)
    x = [0.28, 0.72]
    a = evaluate_state(250.0, 6.0e6, x, m, s, e, mass, K, "stable")
    b = evaluate_state(250.0, 6.0e6, reverse(x), reverse(m), reverse(s),
                       reverse(e), reverse(mass), K[2:-1:1, 2:-1:1], "stable")
    @test a.converged && b.converged
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(a.lnphi, reverse(b.lnphi); rtol=1.0e-9)

    pure = evaluate_pressure(172.0, 1700.0, [1.0], [m[2]],
                             [s[2]], [e[2]], zeros(1, 1))
    binary = evaluate_pressure(172.0, 1700.0, [0.0, 1.0], m, s, e, K)
    @test isapprox(pure.P_Pa, binary.P_Pa; rtol=1.0e-12)
    @test isapprox(pure.Ares_J_mol, binary.Ares_J_mol; rtol=1.0e-12)
end

@testset "Subcritical root selection" begin
    m, s, e, mass, K = parameters((2,), 0.0)
    x = [1.0]
    vapor = evaluate_state(150.0, 5.0e5, x, m, s, e, mass, K, "vapor")
    liquid = evaluate_state(150.0, 5.0e5, x, m, s, e, mass, K, "liquid")
    stable = evaluate_state(150.0, 5.0e5, x, m, s, e, mass, K, "stable")
    @test vapor.converged && liquid.converged && stable.converged
    @test vapor.rho_mol_m3 < liquid.rho_mol_m3
    @test isapprox(stable.Gres_J_mol,
                   min(vapor.Gres_J_mol, liquid.Gres_J_mol); atol=1.0e-7)
end

@testset "Bubble equilibrium" begin
    for (T, ids, x, k) in ((110.0, (1, 2), [0.30, 0.70], 0.03),
                            (200.0, (2, 3), [0.10, 0.90], 0.0),
                            (330.0, (3, 4), [0.45, 0.55], 0.0),
                            (150.0, (2, 3), [1.0, 0.0], 0.0))
        m, s, e, mass, K = parameters(ids, k)
        bubble = bubble_point(T, x, m, s, e, mass, K)
        @test bubble.converged
        if bubble.converged
            @test bubble.P_Pa > 0.0
            @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
            @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-13)
            l = evaluate_state(T, bubble.P_Pa, x, m, s, e, mass, K, "liquid")
            v = evaluate_state(T, bubble.P_Pa, bubble.y_vapor,
                               m, s, e, mass, K, "vapor")
            @test l.converged && v.converged
            @test isapprox(l.rho_mol_m3, bubble.rho_liquid_mol_m3;
                           rtol=1.0e-7)
            @test isapprox(v.rho_mol_m3, bubble.rho_vapor_mol_m3;
                           rtol=1.0e-7)
            @test isapprox(x .* exp.(l.lnphi),
                           bubble.y_vapor .* exp.(v.lnphi);
                           rtol=1.0e-7, atol=1.0e-12)
        end
    end
end

@testset "Invalid input" begin
    m, s, e, mass, K = parameters((1, 2), 0.03)
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [0.5, 0.5],
                                                  m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [0.5, 0.5],
                                                  m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.4],
                                                  m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.1, 1.1],
                                                  m, s, e, K)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, [1.0],
                                                      m, s, e, K)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [0.5, 0.5],
                                               m, s, e, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [0.5, 0.5],
                                               m, s, e, mass, K, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
                                                  m, s, e, [0.0 0.1; 0.2 0.0])
end