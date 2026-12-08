using Test
using ChainEOS

const M = [1.2414, 1.0000, 2.0020, 3.0576]
const S = [3.2992, 3.7039, 3.6184, 3.7983]
const E = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]
const RG = 8.31446261815324

# Public reference values are confined to validation.
# Columns are density, Z, residual Helmholtz energy, enthalpy, entropy.
const REFERENCE = [
    404.64   0.9969    -7.9182      -68.22    -0.1768
    4062.73  0.9929   -50.5755     -608.18    -1.8113
    411.07   0.9813   -46.8815     -163.74    -0.2367
    4815.90  0.8376  -478.8895    -1693.05    -2.7223
    301.06   0.9441  -199.8159     -615.21    -0.5170
    5864.61  0.4847 -2836.5004    -8681.56    -9.5284
    243.31   0.9018  -462.6493    -1444.48    -0.9745
    4475.52  0.4903 -5208.2323   -17111.90   -17.4778
    822.09   0.9814   -47.8709     -216.35    -0.4103
    3561.67  0.9061  -269.2326    -1067.81    -1.8976
    3431.49  0.9405  -177.2957     -837.18    -1.7182
    3333.73  0.9680  -103.8937     -651.16    -1.5698
    596.37   0.9532  -169.1060     -580.44    -0.5830
    3259.66  0.6976 -1287.0971    -4100.81    -4.1349
    2751.76  0.8263  -706.2933    -2441.60    -2.6569
    2483.84  0.9155  -339.8320    -1374.14    -1.7414
    491.64   0.8926  -512.7661    -1676.75    -1.2304
    3525.82  0.4978 -3623.4371   -11748.81   -10.6481
    2820.63  0.6223 -2363.0848    -7785.79    -6.7525
    2363.49  0.7427 -1472.5881    -5068.77    -4.4211
]

@testset "Public homogeneous states" begin
    cases = Tuple[]
    for (i, T) in enumerate((298.15, 298.15, 423.15, 548.15))
        for P in (1.0e6, 1.0e7)
            push!(cases, (T, P, [i], [1.0], zeros(1, 1)))
        end
    end
    for (i, T) in enumerate((298.15, 423.15, 548.15))
        k = i == 1 ? 0.030 : 0.0
        for (P, u) in ((2.0e6, 0.5), (8.0e6, 0.25),
                       (8.0e6, 0.5), (8.0e6, 0.75))
            push!(cases, (T, P, [i, i+1], [u, 1-u], [0.0 k; k 0.0]))
        end
    end
    for (j, (T, P, ids, x, k)) in enumerate(cases)
        state = evaluate_state(T, P, x, M[ids], S[ids], E[ids],
                               MW[ids], k, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, REFERENCE[j,1], rtol=5e-4, atol=0.02)
        @test isapprox(state.Z, REFERENCE[j,2], rtol=5e-4, atol=0.0001)
        @test isapprox(state.Ares_J_mol, REFERENCE[j,3], rtol=7e-4, atol=0.02)
        @test isapprox(state.Hres_J_mol, REFERENCE[j,4], rtol=7e-4, atol=0.05)
        @test isapprox(state.Sres_J_mol_K, REFERENCE[j,5], rtol=8e-4, atol=0.0005)
        fixed = evaluate_pressure(T, state.rho_mol_m3, x,
                                  M[ids], S[ids], E[ids], k)
        @test isapprox(fixed.P_Pa, P, rtol=1e-9)
        @test isapprox(fixed.Z, state.Z, rtol=1e-9)
        @test isapprox(state.Hres_J_mol - T * state.Sres_J_mol_K,
                       state.Ares_J_mol + RG * T * (state.Z - 1),
                       atol=1e-8)
        @test isapprox(sum(x .* state.lnphi) * RG * T,
                       state.Gres_J_mol, atol=1e-8)
    end
end

@testset "Helmholtz derivatives and component ordering" begin
    m, s, e, mw = M[2:3], S[2:3], E[2:3], MW[2:3]
    k = [0.0 0.017; 0.017 0.0]
    T, rho = 340.0, 1600.0
    x = [0.37, 0.63]
    f(t, r, xx) = evaluate_pressure(t, r, xx, m, s, e, k)
    a(t, r, xx) = f(t, r, xx).Ares_J_mol / (RG * t)
    h = 1e-5
    fixed = f(T, rho, x)
    zfd = 1 + (a(T, rho*(1+h), x) - a(T, rho*(1-h), x)) / (2*h)
    @test isapprox(fixed.Z, zfd, atol=1e-8)
    state = evaluate_state(T, fixed.P_Pa, x, m, s, e, mw, k, "vapor")
    @test isapprox(state.rho_mol_m3, rho, rtol=1e-9)
    dx = (a(T, rho, x + [h,-h]) - a(T, rho, x + [-h,h])) / (2*h)
    @test isapprox(state.lnphi[1] - state.lnphi[2], dx, atol=1e-8)
    dT = (a(T*(1+h), rho, x) - a(T*(1-h), rho, x)) / (2*h)
    @test isapprox(state.Hres_J_mol, RG*T*(fixed.Z-1-dT), rtol=1e-7)
    reversed = evaluate_state(T, fixed.P_Pa, reverse(x), reverse(m),
                              reverse(s), reverse(e), reverse(mw), k, "vapor")
    @test isapprox(reversed.rho_mol_m3, rho, rtol=1e-9)
    @test isapprox(reversed.lnphi, reverse(state.lnphi), atol=1e-10)
    zero_state = f(T, 0.0, x)
    @test zero_state.Z == 1.0
    @test zero_state.P_Pa == 0.0
    @test zero_state.Ares_J_mol == 0.0
end

@testset "Bubble equilibrium" begin
    ids = [3,4]
    m, s, e, mw = M[ids], S[ids], E[ids], MW[ids]
    T = 320.0
    x = [0.4, 0.6]
    k = zeros(2,2)
    b = bubble_point(T, x, m, s, e, mw, k)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
        @test isapprox(sum(b.y_vapor), 1.0, atol=1e-14)
        L = evaluate_state(T, b.P_Pa, x, m, s, e, mw, k, "liquid")
        V = evaluate_state(T, b.P_Pa, b.y_vapor, m, s, e, mw, k, "vapor")
        @test isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3, rtol=1e-7)
        @test isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3, rtol=1e-7)
        @test isapprox(log.(x) + L.lnphi,
                       log.(b.y_vapor) + V.lnphi, atol=1e-7)
    end
end

@testset "Input validation" begin
    k = zeros(1,1)
    @test_throws ArgumentError evaluate_pressure(0, 100, [1.0], [1.0],
                                                 [3.7], [150.0], k)
    @test_throws ArgumentError evaluate_pressure(300, -1, [1.0], [1.0],
                                                 [3.7], [150.0], k)
    @test_throws ArgumentError evaluate_pressure(300, 100, [0.9], [1.0],
                                                 [3.7], [150.0], k)
    @test_throws DimensionMismatch evaluate_pressure(300, 100, [1.0],
                                                       [1.0,2.0], [3.7],
                                                       [150.0], k)
    @test_throws ArgumentError evaluate_state(300, 0, [1.0], [1.0],
                                             [3.7], [150.0], [16.0], k, "stable")
    @test_throws ArgumentError evaluate_pressure(300, 100, [0.4,0.6],
                                                 M[1:2], S[1:2], E[1:2],
                                                 [0.0 0.03; 0.04 0.0])
end