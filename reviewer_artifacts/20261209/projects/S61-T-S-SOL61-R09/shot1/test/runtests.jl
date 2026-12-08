using Test
using TitanPCSAFT

const M = [1.2414, 1.0000]
const SIG = [3.2992, 3.7039]
const EPS = [89.223, 150.030]
const MW = [28.0134, 16.0425]
const K = [0.0 0.03; 0.03 0.0]

@testset "Input validation and ideal limit" begin
    @test_throws DomainError evaluate_pressure(0.0, 1.0, [1.0], [1.0],
                                               [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.8], [1.0],
                                                 [3.7], [150.0], zeros(1, 1))
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, [1.0],
                                                     M, SIG, EPS, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.2, 0.8],
                                                 M, SIG, EPS, [0.0 0.03; 0.02 0.0])
    @test_throws DomainError evaluate_state(300.0, -1.0, [0.2, 0.8],
                                            M, SIG, EPS, MW, K, "stable")
    p = evaluate_pressure(300.0, 0.0, [0.2, 0.8], M, SIG, EPS, K)
    @test p.converged && p.P_Pa == 0.0 && p.Z == 1.0 && p.Ares_J_mol == 0.0
    s = evaluate_state(300.0, 1.0e-3, [0.2, 0.8], M, SIG, EPS, MW, K, "stable")
    @test s.converged
    @test isapprox(s.rho_mol_m3, 1.0e-3 / (R * 300.0); rtol=1.0e-7)
    @test maximum(abs.(s.lnphi)) < 1.0e-7
    @test abs(s.Hres_J_mol) < 1.0e-4
end

@testset "Thermodynamic consistency and component order" begin
    T, P = 298.15, 8.0e6
    x = [0.25, 0.75]
    s = evaluate_state(T, P, x, M, SIG, EPS, MW, K, "stable")
    @test s.converged
    p = evaluate_pressure(T, s.rho_mol_m3, x, M, SIG, EPS, K)
    @test isapprox(p.P_Pa, P; rtol=1.0e-8)
    @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol=1.0e-12)
    g = s.Ares_J_mol + R * T * (s.Z - 1.0 - log(s.Z))
    @test isapprox(s.Hres_J_mol - T * s.Sres_PT_J_mol_K, g; atol=1.0e-9)
    @test isapprox(s.Sres_PT_J_mol_K,
                   s.Sres_J_mol_K + R * log(s.Z); atol=1.0e-12)
    @test isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                   s.Ares_J_mol + R * T * (s.Z - 1.0); atol=1.0e-9)
    @test isapprox(sum(x .* s.lnphi) * R * T, g; atol=1.0e-9)

    h = 1.0e-4
    rho = s.rho_mol_m3
    ap = evaluate_pressure(T, rho * (1.0 + h), x, M, SIG, EPS, K).Ares_J_mol
    am = evaluate_pressure(T, rho * (1.0 - h), x, M, SIG, EPS, K).Ares_J_mol
    derivative_Z = 1.0 + (ap - am) / (2.0 * h * R * T)
    @test isapprox(derivative_Z, s.Z; atol=1.0e-7)

    tp = evaluate_pressure(T * (1.0 + h), rho, x, M, SIG, EPS, K)
    tm = evaluate_pressure(T * (1.0 - h), rho, x, M, SIG, EPS, K)
    aT = (tp.Ares_J_mol / (R * T * (1.0 + h)) -
          tm.Ares_J_mol / (R * T * (1.0 - h))) / (2.0 * h * T)
    H = R * T * (-T * aT + s.Z - 1.0)
    @test isapprox(H, s.Hres_J_mol; rtol=1.0e-6)
    S_rho = -(tp.Ares_J_mol - tm.Ares_J_mol) / (2.0 * h * T)
    @test isapprox(S_rho, s.Sres_J_mol_K; rtol=1.0e-6, atol=1.0e-8)

    permutation = [2, 1]
    r = evaluate_state(T, P, x[permutation], M[permutation], SIG[permutation],
                       EPS[permutation], MW[permutation], K[permutation, permutation],
                       "stable")
    @test isapprox(r.rho_mol_m3, s.rho_mol_m3; rtol=1.0e-11)
    @test isapprox(r.lnphi, s.lnphi[permutation]; rtol=1.0e-10)
end

# Frozen public rows are used only in tests. The implementation has no case
# identifiers, tables of states, component-name dispatch, or reference outputs.
const PARAMETERS = [
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770)
]
# i, j (0 means pure), T/K, P/Pa, x1, kij, density, Z, Ares, Hres, Sres(T,rho).
const PUBLIC_ROWS = [
    (1,0,298.15,1e6,1.00,0.00,404.64,0.9969,-7.9182,-68.22,-0.1768),
    (1,0,298.15,1e7,1.00,0.00,4062.73,0.9929,-50.5755,-608.18,-1.8113),
    (2,0,298.15,1e6,1.00,0.00,411.07,0.9813,-46.8815,-163.74,-0.2367),
    (2,0,298.15,1e7,1.00,0.00,4815.90,0.8376,-478.8895,-1693.05,-2.7223),
    (3,0,423.15,1e6,1.00,0.00,301.06,0.9441,-199.8159,-615.21,-0.5170),
    (3,0,423.15,1e7,1.00,0.00,5864.61,0.4847,-2836.5004,-8681.56,-9.5284),
    (4,0,548.15,1e6,1.00,0.00,243.31,0.9018,-462.6493,-1444.48,-0.9745),
    (4,0,548.15,1e7,1.00,0.00,4475.52,0.4903,-5208.2323,-17111.90,-17.4778),
    (1,2,298.15,2e6,0.50,0.03,822.09,0.9814,-47.8709,-216.35,-0.4103),
    (1,2,298.15,8e6,0.25,0.03,3561.67,0.9061,-269.2326,-1067.81,-1.8976),
    (1,2,298.15,8e6,0.50,0.03,3431.49,0.9405,-177.2957,-837.18,-1.7182),
    (1,2,298.15,8e6,0.75,0.03,3333.73,0.9680,-103.8937,-651.16,-1.5698),
    (2,3,423.15,2e6,0.50,0.00,596.37,0.9532,-169.1060,-580.44,-0.5830),
    (2,3,423.15,8e6,0.25,0.00,3259.66,0.6976,-1287.0971,-4100.81,-4.1349),
    (2,3,423.15,8e6,0.50,0.00,2751.76,0.8263,-706.2933,-2441.60,-2.6569),
    (2,3,423.15,8e6,0.75,0.00,2483.84,0.9155,-339.8320,-1374.14,-1.7414),
    (3,4,548.15,2e6,0.50,0.00,491.64,0.8926,-512.7661,-1676.75,-1.2304),
    (3,4,548.15,8e6,0.25,0.00,3525.82,0.4978,-3623.4371,-11748.81,-10.6481),
    (3,4,548.15,8e6,0.50,0.00,2820.63,0.6223,-2363.0848,-7785.79,-6.7525),
    (3,4,548.15,8e6,0.75,0.00,2363.49,0.7427,-1472.5881,-5068.77,-4.4211)
]

@testset "Twenty frozen public states" begin
    for row in PUBLIC_ROWS
        i, j, T, P, x1, k, density, Z, A, H, S = row
        ids = j == 0 ? [i] : [i, j]
        pars = PARAMETERS[ids]
        masses = [v[1] for v in pars]
        m = [v[2] for v in pars]
        sigma = [v[3] for v in pars]
        epsilon = [v[4] for v in pars]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        kij = j == 0 ? zeros(1, 1) : [0.0 k; k 0.0]
        s = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, density; rtol=0.003)
        @test isapprox(s.Z, Z; rtol=0.003, atol=1.0e-4)
        @test isapprox(s.Ares_J_mol, A; rtol=0.02, atol=0.5)
        @test isapprox(s.Hres_J_mol, H; rtol=0.02, atol=0.5)
        @test abs(s.Sres_J_mol_K - S) <= 0.005 + 0.005 * abs(S)
    end
end

@testset "Liquid and vapor roots; binary coexistence" begin
    x = [0.2, 0.8]
    l = evaluate_state(90.0, 1.5e5, x, M, SIG, EPS, MW, K, "liquid")
    v = evaluate_state(90.0, 1.5e5, x, M, SIG, EPS, MW, K, "vapor")
    @test l.converged && v.converged
    @test l.rho_mol_m3 > 10.0 * v.rho_mol_m3
    b = bubble_point(110.0, x, M, SIG, EPS, MW, K)
    @test b.converged && b.P_Pa > 0.0
    @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
    @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
    pl = evaluate_pressure(110.0, b.rho_liquid_mol_m3, x, M, SIG, EPS, K)
    pv = evaluate_pressure(110.0, b.rho_vapor_mol_m3, b.y_vapor, M, SIG, EPS, K)
    @test isapprox(pl.P_Pa, b.P_Pa; rtol=1.0e-7)
    @test isapprox(pv.P_Pa, b.P_Pa; rtol=1.0e-7)
    mismatch = log.(x) .+ b.lnphi_liquid .-
               log.(b.y_vapor) .- b.lnphi_vapor
    @test maximum(abs.(mismatch)) < 5.0e-7
    pure = bubble_point(110.0, [0.0, 1.0], M, SIG, EPS, MW, K)
    @test pure.converged && pure.y_vapor == [0.0, 1.0]
    @test pure.rho_liquid_mol_m3 > pure.rho_vapor_mol_m3
end