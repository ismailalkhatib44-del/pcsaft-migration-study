using Test
using PCSAFT

const TEST_R = 8.31446261815324

# Parameters and rounded reference values from the supplied public packet.
const M = [1.2414, 1.0000, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const ENERGY = [89.223, 150.030, 208.110, 236.770]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

const EXPECTED = [
    404.64  0.9969    -7.9182    -68.22   -0.1768
    4062.73 0.9929   -50.5755   -608.18   -1.8113
    411.07  0.9813   -46.8815   -163.74   -0.2367
    4815.90 0.8376  -478.8895  -1693.05   -2.7223
    301.06  0.9441  -199.8159   -615.21   -0.5170
    5864.61 0.4847 -2836.5004  -8681.56   -9.5284
    243.31  0.9018  -462.6493  -1444.48   -0.9745
    4475.52 0.4903 -5208.2323 -17111.90  -17.4778
    822.09  0.9814   -47.8709   -216.35   -0.4103
    3561.67 0.9061  -269.2326  -1067.81   -1.8976
    3431.49 0.9405  -177.2957   -837.18   -1.7182
    3333.73 0.9680  -103.8937   -651.16   -1.5698
    596.37  0.9532  -169.1060   -580.44   -0.5830
    3259.66 0.6976 -1287.0971  -4100.81   -4.1349
    2751.76 0.8263  -706.2933  -2441.60   -2.6569
    2483.84 0.9155  -339.8320  -1374.14   -1.7414
    491.64  0.8926  -512.7661  -1676.75   -1.2304
    3525.82 0.4978 -3623.4371 -11748.81  -10.6481
    2820.63 0.6223 -2363.0848  -7785.79   -6.7525
    2363.49 0.7427 -1472.5881  -5068.77   -4.4211
]

function public_cases()
    cases = []
    for (i, temperature) in enumerate([298.15, 298.15, 423.15, 548.15])
        for pressure in (1.0e6, 1.0e7)
            push!(cases, (ids=[i], T=temperature, P=pressure,
                          x=[1.0], kij=zeros(1, 1)))
        end
    end
    for (ids, temperature, interaction) in (
        ([1, 2], 298.15, 0.03),
        ([2, 3], 423.15, 0.0),
        ([3, 4], 548.15, 0.0),
    )
        for (pressure, fraction) in ((2.0e6, 0.5), (8.0e6, 0.25),
                                    (8.0e6, 0.5), (8.0e6, 0.75))
            push!(cases, (ids=ids, T=temperature, P=pressure,
                          x=[fraction, 1.0 - fraction],
                          kij=[0.0 interaction; interaction 0.0]))
        end
    end
    return cases
end

@testset "Supplied public reference states" begin
    for (i, c) in enumerate(public_cases())
        ids = c.ids
        s = evaluate_state(c.T, c.P, c.x, M[ids], SIGMA[ids],
                           ENERGY[ids], MASS[ids], c.kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, EXPECTED[i, 1]; rtol=3e-4, atol=0.02)
        @test isapprox(s.Z, EXPECTED[i, 2]; atol=1.5e-4)
        @test isapprox(s.Ares_J_mol, EXPECTED[i, 3]; rtol=1.5e-3, atol=0.05)
        @test isapprox(s.Hres_J_mol, EXPECTED[i, 4]; rtol=1.5e-3, atol=0.05)
        @test isapprox(s.Sres_J_mol_K, EXPECTED[i, 5]; rtol=3e-3, atol=0.002)
        p = evaluate_pressure(c.T, s.rho_mol_m3, c.x, M[ids], SIGMA[ids],
                              ENERGY[ids], c.kij)
        @test p.converged
        @test isapprox(p.P_Pa, c.P; rtol=2e-8, atol=1e-7)
        @test isapprox(s.Gres_J_mol,
                       s.Hres_J_mol - c.T * s.Sres_TP_J_mol_K;
                       rtol=1e-11, atol=1e-9)
        @test isapprox(sum(c.x .* s.lnphi) * TEST_R * c.T,
                       s.Gres_J_mol; rtol=1e-11, atol=1e-9)
    end
end

@testset "Thermodynamic derivatives and permutation invariance" begin
    ids = [2, 3]
    T, P, x = 330.0, 2.0e6, [0.35, 0.65]
    k = [0.0 0.017; 0.017 0.0]
    s = evaluate_state(T, P, x, M[ids], SIGMA[ids], ENERGY[ids],
                       MASS[ids], k, "stable")
    @test s.converged
    rho = s.rho_mol_m3
    dr = rho * 1e-5
    pplus = evaluate_pressure(T, rho + dr, x, M[ids], SIGMA[ids], ENERGY[ids], k)
    pminus = evaluate_pressure(T, rho - dr, x, M[ids], SIGMA[ids], ENERGY[ids], k)
    arho = (pplus.Ares_J_mol - pminus.Ares_J_mol) / (2dr)
    @test isapprox(rho * TEST_R * T + rho^2 * arho, P; rtol=2e-6)

    dt = T * 1e-5
    tplus = evaluate_pressure(T + dt, rho, x, M[ids], SIGMA[ids], ENERGY[ids], k)
    tminus = evaluate_pressure(T - dt, rho, x, M[ids], SIGMA[ids], ENERGY[ids], k)
    at = (tplus.Ares_J_mol - tminus.Ares_J_mol) / (2dt)
    @test isapprox(-at, s.Sres_J_mol_K; rtol=2e-6, atol=1e-7)
    @test isapprox(s.Ares_J_mol - T * at + TEST_R * T * (s.Z - 1.0),
                   s.Hres_J_mol; rtol=2e-6, atol=1e-5)

    reverse_ids = reverse(ids)
    reverse_state = evaluate_state(
        T, P, reverse(x), M[reverse_ids], SIGMA[reverse_ids],
        ENERGY[reverse_ids], MASS[reverse_ids], k[[2, 1], [2, 1]], "stable",
    )
    @test reverse_state.converged
    @test isapprox(reverse_state.rho_mol_m3, rho; rtol=1e-10)
    @test isapprox(reverse(reverse_state.lnphi), s.lnphi; rtol=1e-9, atol=1e-10)
end

@testset "Limits and invalid inputs" begin
    k = zeros(1, 1)
    vacuum = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.7], [150.0], k)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1e-8, [1.0], [1.0], [3.7], [150.0], k)
    @test dilute.Z ≈ 1.0 atol=1e-10

    @test_throws ArgumentError evaluate_pressure(
        -1.0, 100.0, [1.0], [1.0], [3.7], [150.0], k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0], k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.7], [1.0], [3.7], [150.0], k)
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], [1.0], [3.7], [150.0], [16.0], k, "stable")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 2.0], [3.7, 3.8],
        [150.0, 200.0], [0.0 0.1; 0.2 0.0])
end

@testset "Binary coexistence" begin
    ids = [3, 4]
    x = [0.5, 0.5]
    k = zeros(2, 2)
    b = bubble_point(300.0, x, M[ids], SIGMA[ids], ENERGY[ids], MASS[ids], k)
    @test b.converged
    if b.converged
        @test sum(b.y_vapor) ≈ 1.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(300.0, b.P_Pa, x, M[ids], SIGMA[ids],
                           ENERGY[ids], MASS[ids], k, "liquid")
        v = evaluate_state(300.0, b.P_Pa, b.y_vapor, M[ids], SIGMA[ids],
                           ENERGY[ids], MASS[ids], k, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) + l.lnphi -
                           log.(b.y_vapor) - v.lnphi)) < 1e-6
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-7)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-7)
    end
end