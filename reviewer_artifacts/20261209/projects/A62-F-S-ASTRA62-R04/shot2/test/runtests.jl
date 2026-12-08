using Test

# Exercise the same standalone entry file named in submission.toml.
include(joinpath(@__DIR__, "..", "src", "ChainEOS.jl"))
using .ChainEOS

const M = [1.2414, 1.0000, 2.0020, 3.0576]
const S = [3.2992, 3.7039, 3.6184, 3.7983]
const E = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]
const RG = 8.31446261815324

# Supplied public validation data, isolated from the implementation.
# Columns are molar density, mass density, Z, Ares, Hres and Sres.
const REFERENCE = [
    404.64    11.34  0.9969    -7.9182      -68.22    -0.1768
    4062.73  113.81  0.9929   -50.5755     -608.18    -1.8113
    411.07     6.59  0.9813   -46.8815     -163.74    -0.2367
    4815.90   77.26  0.8376  -478.8895    -1693.05    -2.7223
    301.06    13.28  0.9441  -199.8159     -615.21    -0.5170
    5864.61  258.60  0.4847 -2836.5004    -8681.56    -9.5284
    243.31    20.97  0.9018  -462.6493    -1444.48    -0.9745
    4475.52  385.68  0.4903 -5208.2323   -17111.90   -17.4778
    822.09    18.11  0.9814   -47.8709     -216.35    -0.4103
    3561.67   67.80  0.9061  -269.2326    -1067.81    -1.8976
    3431.49   75.59  0.9405  -177.2957     -837.18    -1.7182
    3333.73   83.41  0.9680  -103.8937     -651.16    -1.5698
    596.37    17.93  0.9532  -169.1060     -580.44    -0.5830
    3259.66  120.88  0.6976 -1287.0971    -4100.81    -4.1349
    2751.76   82.74  0.8263  -706.2933    -2441.60    -2.6569
    2483.84   57.27  0.9155  -339.8320    -1374.14    -1.7414
    491.64    32.02  0.8926  -512.7661    -1676.75    -1.2304
    3525.82  266.75  0.4978 -3623.4371   -11748.81   -10.6481
    2820.63  183.72  0.6223 -2363.0848    -7785.79    -6.7525
    2363.49  129.08  0.7427 -1472.5881    -5068.77    -4.4211
]

@testset "Standalone entry points" begin
    @test isdefined(ChainEOS, :evaluate_state)
    @test isdefined(ChainEOS, :evaluate_pressure)
    @test isdefined(ChainEOS, :bubble_point)

    x = [1.0]
    k = zeros(1,1)

    r = evaluate_state(298.15, 1.0e6, x, M[1:1], S[1:1],
                       E[1:1], MW[1:1], k, "stable")

    @test r.converged
    @test r isa NamedTuple
    @test all(isfinite, (r.rho_mol_m3, r.rho_kg_m3, r.Z,
                         r.Ares_J_mol, r.Hres_J_mol, r.Sres_J_mol_K))
    @test r.molar_density_mol_m3 == r.rho_mol_m3
    @test r.mass_density_kg_m3 == r.rho_kg_m3
    @test length(r.lnphi) == 1
    @test all(isfinite, r.lnphi)
    @test r.phi == exp.(r.lnphi)

    a = evaluate_pressure(298.15, 500.0, x, M[1:1], S[1:1],
                          E[1:1], k)
    b = evaluate_pressure(298.15, 500.0, x, M[1:1], S[1:1],
                          E[1:1], [[0.0]])
    @test a == b

    symbol_state = evaluate_state(298.15, 1.0e6, (1.0,), (M[1],),
                                  (S[1],), (E[1],), (MW[1],),
                                  ((0.0,),), :stable)
    @test symbol_state == r
end

@testset "Directional differentiation" begin
    t = ChainEOS.Tangent(2.0, 1.0)
    @test (t^3).v == 8.0
    @test (t^3).d == 12.0
    @test (1.0 / t).d == -0.25
    @test (t / t).d == 0.0
    @test log1p(t).d == 1.0 / 3.0
    @test exp(t).d == exp(2.0)

    T, x, c = ChainEOS._inputs(298.15, [1.0], M[1:1], S[1:1],
                               E[1:1], zeros(1,1))
    p = ChainEOS._mix(T, x, c)
    @test ChainEOS._slope(p, 0.0) == 1.0

    for eta in (0.001, 0.05, 0.20, 0.40)
        h = 1.0e-6
        fd = (ChainEOS._pred(p, eta+h) -
              ChainEOS._pred(p, eta-h)) / (2.0*h)
        @test isapprox(ChainEOS._slope(p, eta), fd,
                       rtol=1.0e-7, atol=1.0e-8)
    end
end

@testset "Public homogeneous states" begin
    cases = Tuple[]

    for (i, T) in enumerate((298.15, 298.15, 423.15, 548.15))
        for P in (1.0e6, 1.0e7)
            push!(cases, (T, P, [i], [1.0], zeros(1,1)))
        end
    end

    for (i, T) in enumerate((298.15, 423.15, 548.15))
        k = i == 1 ? 0.030 : 0.0
        for (P, u) in ((2.0e6, 0.5), (8.0e6, 0.25),
                       (8.0e6, 0.5), (8.0e6, 0.75))
            push!(cases, (T, P, [i, i+1], [u, 1-u], [0.0 k; k 0.0]))
        end
    end

    @test length(cases) == size(REFERENCE, 1)

    for (j, (T, P, ids, x, k)) in enumerate(cases)
        @testset "Public row $j" begin
            state = evaluate_state(T, P, x, M[ids], S[ids], E[ids],
                                   MW[ids], k, "stable")
            ref = REFERENCE[j,:]

            @test state.converged
            @test abs(state.rho_mol_m3 - ref[1]) <= 0.05 + 0.001 * abs(ref[1])
            @test abs(state.rho_kg_m3 - ref[2]) <= 0.01 + 0.001 * abs(ref[2])
            @test abs(state.Z - ref[3]) <= 0.00005 + 0.001 * abs(ref[3])
            @test abs(state.Ares_J_mol - ref[4]) <= 0.5 + 0.005 * abs(ref[4])
            @test abs(state.Hres_J_mol - ref[5]) <= 0.5 + 0.005 * abs(ref[5])
            @test abs(state.Sres_J_mol_K - ref[6]) <= 0.005 + 0.005 * abs(ref[6])

            @test all(isfinite, state.lnphi)
            @test all(v -> v > 0.0, state.phi)
            @test isapprox(log.(state.phi), state.lnphi, atol=1.0e-14)

            fixed = evaluate_pressure(T, state.rho_mol_m3, x,
                                      M[ids], S[ids], E[ids], k)
            @test fixed.converged
            @test isapprox(fixed.P_Pa, P, rtol=1e-9)
            @test isapprox(fixed.Z, state.Z, rtol=1e-9)
            @test isapprox(fixed.Ares_J_mol, state.Ares_J_mol, atol=1e-8)

            @test isapprox(state.Hres_J_mol - T * state.Sres_J_mol_K,
                           state.Ares_J_mol + RG * T * (state.Z - 1.0),
                           atol=1e-8)

            @test isapprox(sum(x .* state.lnphi) * RG * T,
                           state.Gres_J_mol, atol=1e-8)

            @test isapprox(state.Hres_J_mol - T * state.Sres_TP_J_mol_K,
                           state.Gres_J_mol, atol=1e-8)
        end
    end
end

@testset "Helmholtz derivatives and component ordering" begin
    m, s, e, mw = M[2:3], S[2:3], E[2:3], MW[2:3]
    k = [0.0 0.017; 0.017 0.0]
    T, rho = 340.0, 1600.0
    x = [0.37, 0.63]

    f(t, r, xx) = evaluate_pressure(t, r, xx, m, s, e, k)
    a(t, r, xx) = f(t, r, xx).Ares_J_mol / (RG * t)

    h = 1.0e-5
    fixed = f(T, rho, x)
    zfd = 1.0 + (a(T, rho*(1+h), x) -
                  a(T, rho*(1-h), x)) / (2*h)

    @test isapprox(fixed.Z, zfd, atol=1e-8)

    state = evaluate_state(T, fixed.P_Pa, x, m, s, e, mw, k, "vapor")
    @test isapprox(state.rho_mol_m3, rho, rtol=1e-9)

    dx = (a(T, rho, x + [h,-h]) -
          a(T, rho, x + [-h,h])) / (2*h)

    @test isapprox(state.lnphi[1] - state.lnphi[2], dx, atol=1e-8)

    dT = (a(T*(1+h), rho, x) - a(T*(1-h), rho, x)) / (2*h)

    @test isapprox(state.Hres_J_mol, RG*T*(fixed.Z-1-dT), rtol=1e-7)
    @test isapprox(state.Sres_J_mol_K, -RG*(a(T,rho,x)+dT), rtol=1e-7)

    reversed = evaluate_state(T, fixed.P_Pa, reverse(x), reverse(m),
                              reverse(s), reverse(e), reverse(mw), k, "vapor")
    @test isapprox(reversed.rho_mol_m3, rho, rtol=1e-9)
    @test isapprox(reversed.lnphi, reverse(state.lnphi), atol=1e-10)

    nested = evaluate_pressure(T, rho, x, m, s, e,
                               [[0.0,0.017],[0.017,0.0]])
    @test nested == fixed

    zero_state = f(T, 0.0, x)
    @test zero_state.Z == 1.0
    @test zero_state.P_Pa == 0.0
    @test zero_state.Ares_J_mol == 0.0
end

@testset "Pure component limits" begin
    T = 298.15
    P = 1.0e6
    k = [0.0 0.030; 0.030 0.0]

    for i in 1:2
        x = i == 1 ? [1.0, 0.0] : [0.0, 1.0]

        mixture = evaluate_state(T, P, x, M[1:2], S[1:2],
                                 E[1:2], MW[1:2], k, "stable")

        pure = evaluate_state(T, P, [1.0], [M[i]], [S[i]],
                              [E[i]], [MW[i]], zeros(1,1), "stable")

        @test isapprox(mixture.rho_mol_m3, pure.rho_mol_m3, rtol=1e-10)
        @test isapprox(mixture.Ares_J_mol, pure.Ares_J_mol, atol=1e-8)
        @test isapprox(mixture.Hres_J_mol, pure.Hres_J_mol, atol=1e-8)
        @test isapprox(mixture.Sres_J_mol_K, pure.Sres_J_mol_K, atol=1e-10)
        @test isapprox(mixture.lnphi[i], pure.lnphi[1], atol=1e-10)
        @test all(isfinite, mixture.lnphi)
    end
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
        @test b.P_Pa > 0.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
        @test isapprox(sum(b.y_vapor), 1.0, atol=1e-14)

        L = evaluate_state(T, b.P_Pa, x, m, s, e, mw, k, "liquid")
        V = evaluate_state(T, b.P_Pa, b.y_vapor, m, s, e, mw, k, "vapor")

        @test isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3, rtol=1e-7)
        @test isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3, rtol=1e-7)

        @test isapprox(log.(x) + L.lnphi,
                       log.(b.y_vapor) + V.lnphi, atol=1e-7)

        pL = evaluate_pressure(T, b.rho_liquid_mol_m3, x, m, s, e, k)
        pV = evaluate_pressure(T, b.rho_vapor_mol_m3,
                               b.y_vapor, m, s, e, k)

        @test isapprox(pL.P_Pa, b.P_Pa, rtol=1e-7)
        @test isapprox(pV.P_Pa, b.P_Pa, rtol=1e-7)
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
    @test_throws ArgumentError evaluate_pressure(300, 100, [NaN], [1.0],
                                                 [3.7], [150.0], k)
    @test_throws DimensionMismatch evaluate_pressure(300, 100, [1.0],
                                                      [1.0,2.0], [3.7],
                                                      [150.0], k)

    @test_throws ArgumentError evaluate_state(300, 0, [1.0], [1.0],
                                             [3.7], [150.0], [16.0],
                                             k, "stable")

    @test_throws ArgumentError evaluate_pressure(300, 100, [0.4,0.6],
                                                 M[1:2], S[1:2], E[1:2],
                                                 [0.0 0.03; 0.04 0.0])

    @test_throws DimensionMismatch evaluate_pressure(300, 100, [0.4,0.6],
                                                      M[1:2], S[1:2], E[1:2],
                                                      [[0.0],[0.0]])

    @test_throws ArgumentError evaluate_state(300, 1e5, [1.0], [1.0],
                                             [3.7], [150.0], [16.0],
                                             k, "unknown")

    @test_throws DimensionMismatch bubble_point(300, [1.0], [1.0],
                                                [3.7], [150.0], [16.0], k)

    @test_throws ArgumentError evaluate_pressure(300, 100, [-0.1,1.1],
                                                 M[1:2], S[1:2], E[1:2],
                                                 zeros(2,2))
end