using Test
using TitanPCSAFT

const MS = [1.2414, 1.0, 2.0020, 3.0576]
const SIGMAS = [3.2992, 3.7039, 3.6184, 3.7983]
const ENERGIES = [89.223, 150.030, 208.110, 236.770]
const MASSES = [28.0134, 16.0425, 44.0956, 86.1754]

# Supplied EgiChem reference rows are validation data only. The entropy
# column uses the same-temperature, same-density ideal-gas reference.
const PUBLIC_REFERENCE = [
    (298.15, 1.0e6, [1], 1.0, 0.0,
        (404.64, 0.9969, -7.9182, -68.22, -0.1768)),
    (298.15, 1.0e7, [1], 1.0, 0.0,
        (4062.73, 0.9929, -50.5755, -608.18, -1.8113)),
    (298.15, 1.0e6, [2], 1.0, 0.0,
        (411.07, 0.9813, -46.8815, -163.74, -0.2367)),
    (298.15, 1.0e7, [2], 1.0, 0.0,
        (4815.90, 0.8376, -478.8895, -1693.05, -2.7223)),
    (423.15, 1.0e6, [3], 1.0, 0.0,
        (301.06, 0.9441, -199.8159, -615.21, -0.5170)),
    (423.15, 1.0e7, [3], 1.0, 0.0,
        (5864.61, 0.4847, -2836.5004, -8681.56, -9.5284)),
    (548.15, 1.0e6, [4], 1.0, 0.0,
        (243.31, 0.9018, -462.6493, -1444.48, -0.9745)),
    (548.15, 1.0e7, [4], 1.0, 0.0,
        (4475.52, 0.4903, -5208.2323, -17111.90, -17.4778)),
    (298.15, 2.0e6, [1, 2], 0.5, 0.03,
        (822.09, 0.9814, -47.8709, -216.35, -0.4103)),
    (298.15, 8.0e6, [1, 2], 0.25, 0.03,
        (3561.67, 0.9061, -269.2326, -1067.81, -1.8976)),
    (298.15, 8.0e6, [1, 2], 0.5, 0.03,
        (3431.49, 0.9405, -177.2957, -837.18, -1.7182)),
    (298.15, 8.0e6, [1, 2], 0.75, 0.03,
        (3333.73, 0.9680, -103.8937, -651.16, -1.5698)),
    (423.15, 2.0e6, [2, 3], 0.5, 0.0,
        (596.37, 0.9532, -169.1060, -580.44, -0.5830)),
    (423.15, 8.0e6, [2, 3], 0.25, 0.0,
        (3259.66, 0.6976, -1287.0971, -4100.81, -4.1349)),
    (423.15, 8.0e6, [2, 3], 0.5, 0.0,
        (2751.76, 0.8263, -706.2933, -2441.60, -2.6569)),
    (423.15, 8.0e6, [2, 3], 0.75, 0.0,
        (2483.84, 0.9155, -339.8320, -1374.14, -1.7414)),
    (548.15, 2.0e6, [3, 4], 0.5, 0.0,
        (491.64, 0.8926, -512.7661, -1676.75, -1.2304)),
    (548.15, 8.0e6, [3, 4], 0.25, 0.0,
        (3525.82, 0.4978, -3623.4371, -11748.81, -10.6481)),
    (548.15, 8.0e6, [3, 4], 0.5, 0.0,
        (2820.63, 0.6223, -2363.0848, -7785.79, -6.7525)),
    (548.15, 8.0e6, [3, 4], 0.75, 0.0,
        (2363.49, 0.7427, -1472.5881, -5068.77, -4.4211))
]

@testset "Supplied public states and identities" begin
    for (T, P, ids, x1, k, expected) in PUBLIC_REFERENCE
        n = length(ids)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = k
            kij[2, 1] = k
        end
        m, s, e, mass = MS[ids], SIGMAS[ids], ENERGIES[ids], MASSES[ids]
        r = evaluate_state(T, P, x, m, s, e, mass, kij, "stable")
        @test r.converged
        @test isapprox(r.rho_mol_m3, expected[1]; rtol=3.0e-4, atol=0.03)
        @test isapprox(r.Z, expected[2]; rtol=3.0e-4, atol=6.0e-5)
        @test isapprox(r.Ares_J_mol, expected[3]; rtol=5.0e-4, atol=0.10)
        @test isapprox(r.Hres_J_mol, expected[4]; rtol=5.0e-4, atol=0.15)
        @test isapprox(r.Sres_J_mol_K, expected[5]; rtol=5.0e-4, atol=0.003)
        @test isapprox(P, r.rho_mol_m3 * R * T * r.Z; rtol=1.0e-12)
        @test isapprox(r.Gres_J_mol,
            r.Hres_J_mol - T * r.Sres_PT_J_mol_K; rtol=1.0e-11, atol=1.0e-8)
        @test isapprox(sum(x .* r.lnphi) * R * T, r.Gres_J_mol;
                       rtol=1.0e-11, atol=1.0e-8)

        fixed = evaluate_pressure(T, r.rho_mol_m3, x, m, s, e, kij)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=2.0e-7, atol=0.002)
        @test isapprox(fixed.Ares_J_mol, r.Ares_J_mol; rtol=1.0e-12)

        h = T * 2.0e-5
        ap = evaluate_pressure(T + h, r.rho_mol_m3, x, m, s, e, kij).Ares_J_mol
        am = evaluate_pressure(T - h, r.rho_mol_m3, x, m, s, e, kij).Ares_J_mol
        derivative = (ap - am) / (2.0 * h)
        @test isapprox(r.Sres_J_mol_K, -derivative; rtol=2.0e-7, atol=2.0e-6)
        h_from_a = r.Ares_J_mol - T * derivative + R * T * (r.Z - 1.0)
        @test isapprox(r.Hres_J_mol, h_from_a; rtol=2.0e-7, atol=0.001)

        dr = r.rho_mol_m3 * 1.0e-5
        arplus = evaluate_pressure(T, r.rho_mol_m3 + dr, x, m, s, e, kij).Ares_J_mol
        arminus = evaluate_pressure(T, r.rho_mol_m3 - dr, x, m, s, e, kij).Ares_J_mol
        z_from_a = 1.0 + r.rho_mol_m3 / (R * T) *
                          (arplus - arminus) / (2.0 * dr)
        @test isapprox(r.Z, z_from_a; rtol=3.0e-7, atol=2.0e-7)
    end
end

@testset "Permutation, endpoints and dilute limit" begin
    x = [0.25, 0.75]
    m, s, e, mass = MS[1:2], SIGMAS[1:2], ENERGIES[1:2], MASSES[1:2]
    kij = [0.0 0.03; 0.03 0.0]
    a = evaluate_state(298.15, 8.0e6, x, m, s, e, mass, kij, "stable")
    order = [2, 1]
    b = evaluate_state(298.15, 8.0e6, x[order], m[order], s[order],
                       e[order], mass[order], kij[order, order], "stable")
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(a.lnphi[order], b.lnphi; rtol=1.0e-9, atol=1.0e-9)

    endpoint = evaluate_state(298.15, 1.0e6, [0.0, 1.0],
                              m, s, e, mass, kij, "stable")
    pure = evaluate_state(298.15, 1.0e6, [1.0], [m[2]], [s[2]],
                          [e[2]], [mass[2]], zeros(1, 1), "stable")
    @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(endpoint.lnphi[2], pure.lnphi[1]; atol=1.0e-10)
    @test all(isfinite, endpoint.lnphi)

    dilute = evaluate_pressure(300.0, 1.0e-7, x, m, s, e, kij)
    @test isapprox(dilute.Z, 1.0; atol=1.0e-9)
    @test abs(dilute.Ares_J_mol) < 1.0e-5
end

@testset "Binary equilibrium" begin
    x = [0.2, 0.8]
    m, s, e, mass = MS[1:2], SIGMAS[1:2], ENERGIES[1:2], MASSES[1:2]
    kij = [0.0 0.03; 0.03 0.0]
    b = bubble_point(110.0, x, m, s, e, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test all(t -> t > 0.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.0, b.P_Pa, x, m, s, e, mass, kij, "liquid")
        v = evaluate_state(110.0, b.P_Pa, b.y_vapor,
                           m, s, e, mass, kij, "vapor")
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-8)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-8)
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(b.y_vapor) .- v.lnphi)) < 1.0e-6
    end
end

@testset "Validation" begin
    m, s, e, mass = MS[1:2], SIGMAS[1:2], ENERGIES[1:2], MASSES[1:2]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    @test_throws ArgumentError evaluate_state(0.0, 1.0e5, x, m, s, e, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, x, m, s, e, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, x, m, s, e, mass, kij, "other")
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, s, e, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.2, 0.7], m, s, e, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.2, 1.2], m, s, e, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, [1.0], s, e, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, s, e,
                                                 [0.0 0.03; 0.02 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, s, e,
                                                 [0.01 0.03; 0.03 0.0])
    @test_throws ArgumentError evaluate_pressure(NaN, 1.0, x, m, s, e, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, [0.0, 3.0], e, kij)
end