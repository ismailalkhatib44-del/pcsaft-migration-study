using Test
using PCSAFT

const M = [1.2414, 1.0000, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSILON = [89.223, 150.030, 208.110, 236.770]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

# Public references are validation data only; the implementation contains
# no fixture dispatch or compound-name lookup.
const ROWS = [
    ([1], 298.15, 1.0e6, [1.0], 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ([1], 298.15, 1.0e7, [1.0], 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1.0e6, [1.0], 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ([2], 298.15, 1.0e7, [1.0], 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1.0e6, [1.0], 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ([3], 423.15, 1.0e7, [1.0], 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1.0e6, [1.0], 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ([4], 548.15, 1.0e7, [1.0], 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ([1,2], 298.15, 2.0e6, [0.5,0.5], 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ([1,2], 298.15, 8.0e6, [0.25,0.75], 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ([1,2], 298.15, 8.0e6, [0.5,0.5], 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ([1,2], 298.15, 8.0e6, [0.75,0.25], 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ([2,3], 423.15, 2.0e6, [0.5,0.5], 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ([2,3], 423.15, 8.0e6, [0.25,0.75], 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ([2,3], 423.15, 8.0e6, [0.5,0.5], 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ([2,3], 423.15, 8.0e6, [0.75,0.25], 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ([3,4], 548.15, 2.0e6, [0.5,0.5], 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ([3,4], 548.15, 8.0e6, [0.25,0.75], 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ([3,4], 548.15, 8.0e6, [0.5,0.5], 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ([3,4], 548.15, 8.0e6, [0.75,0.25], 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Supplied public states" begin
    for row in ROWS
        ids, T, P, x, k, rho, Z, A, H, S = row
        n = length(ids)
        kij = zeros(n, n)
        n == 2 && (kij[1,2] = kij[2,1] = k)
        s = evaluate_state(T, P, x, M[ids], SIGMA[ids], EPSILON[ids],
                           MASS[ids], kij, "stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, rho; rtol=4.0e-4, atol=0.02)
            @test isapprox(s.Z, Z; rtol=2.0e-4, atol=6.0e-5)
            @test isapprox(s.Ares_J_mol, A; rtol=4.0e-4, atol=0.2)
            @test isapprox(s.Hres_J_mol, H; rtol=3.0e-3, atol=2.0)
            @test isapprox(s.Sres_J_mol_K, S; rtol=3.0e-3, atol=0.02)
            p = evaluate_pressure(T, s.rho_mol_m3, x, M[ids], SIGMA[ids],
                                  EPSILON[ids], kij)
            @test p.converged
            @test isapprox(p.P_Pa, P; rtol=2.0e-8)
            @test isapprox(sum(x .* s.lnphi),
                           s.Gres_TP_J_mol / (R * T); atol=1.0e-10)
        end
    end
end

@testset "Helmholtz derivative identities and limits" begin
    ids = [2,3]
    T, rho, x = 420.0, 2500.0, [0.35,0.65]
    m, sig, eps, mass = M[ids], SIGMA[ids], EPSILON[ids], MASS[ids]
    kij = [0.0 0.017; 0.017 0.0]
    p = evaluate_pressure(T, rho, x, m, sig, eps, kij)
    @test p.converged
    dr = rho * 1.0e-5
    ap = evaluate_pressure(T, rho + dr, x, m, sig, eps, kij).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sig, eps, kij).Ares_J_mol
    zd = 1.0 + rho * (ap - am) / (2.0 * dr * R * T)
    @test isapprox(p.Z, zd; rtol=2.0e-8, atol=1.0e-9)
    s = evaluate_state(T, p.P_Pa, x, m, sig, eps, mass, kij, "stable")
    @test s.converged
    if s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=1.0e-8)
        dt = T * 1.0e-5
        atp = evaluate_pressure(T + dt, rho, x, m, sig, eps, kij).Ares_J_mol / (R * (T + dt))
        atm = evaluate_pressure(T - dt, rho, x, m, sig, eps, kij).Ares_J_mol / (R * (T - dt))
        aT = (atp - atm) / (2.0 * dt)
        @test isapprox(s.Hres_J_mol,
                       R * T * (-T * aT + s.Z - 1.0);
                       rtol=2.0e-7, atol=1.0e-5)
        @test isapprox(s.Sres_TP_J_mol_K,
                       s.Sres_J_mol_K + R * log(s.Z); atol=1.0e-12)
        @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                       s.Gres_TP_J_mol; atol=1.0e-8)
    end
    vacuum = evaluate_pressure(T, 0.0, x, m, sig, eps, kij)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0
    dilute = evaluate_pressure(T, 1.0e-5, x, m, sig, eps, kij)
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
    perm = [2,1]
    p2 = evaluate_pressure(T, rho, x[perm], m[perm], sig[perm], eps[perm],
                          kij[perm,perm])
    @test isapprox(p.P_Pa, p2.P_Pa; rtol=1.0e-12)
    @test isapprox(p.Ares_J_mol, p2.Ares_J_mol; rtol=1.0e-12)
    endpoint = evaluate_pressure(T, rho, [1.0,0.0], m, sig, eps, kij)
    pure = evaluate_pressure(T, rho, [1.0], [m[1]], [sig[1]], [eps[1]], zeros(1,1))
    @test isapprox(endpoint.P_Pa, pure.P_Pa; rtol=1.0e-12)
    @test isapprox(endpoint.Ares_J_mol, pure.Ares_J_mol; rtol=1.0e-12)
end

@testset "Binary bubble and pure endpoint" begin
    ids = [3,4]
    T, x = 300.0, [0.4,0.6]
    m, sig, eps, mass = M[ids], SIGMA[ids], EPSILON[ids], MASS[ids]
    kij = zeros(2,2)
    b = bubble_point(T, x, m, sig, eps, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, m, sig, eps, mass, kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sig, eps, mass, kij, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            @test maximum(abs.(log.(x) .+ l.lnphi .-
                               log.(b.y_vapor) .- v.lnphi)) < 3.0e-7
            @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=2.0e-6)
            @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=2.0e-6)
        end
    end
    endpoint = bubble_point(T, [1.0,0.0], m, sig, eps, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0,0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end

@testset "Input rejection" begin
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0],
        [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0],
        [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.4],
        [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.1,1.1],
        [1.0,2.0], [3.7,3.6], [150.0,208.0], zeros(2,2))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5,0.5],
        [1.0,2.0], [3.7,3.6], [150.0,208.0], [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0],
        [1.0], [3.7], [150.0], [16.0], zeros(1,1), "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0],
        [1.0], [3.7], [150.0], [16.0], zeros(1,1), "unknown")
end