using Test
using PCSAFT

const MM = [28.0134, 16.0425, 44.0956, 86.1754]
const SEG = [1.2414, 1.0000, 2.0020, 3.0576]
const SIG = [3.2992, 3.7039, 3.6184, 3.7983]
const EPS = [89.223, 150.030, 208.110, 236.770]

# Supplied rounded public reference rows: T, P, component indices,
# component-1 fraction, kij, rho, Z, Ares, Hres, Sres(T,rho).
const PUBLIC_ROWS = [
    (298.15, 1e6, [1], 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, [1], 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, [2], 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, [2], 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, [3], 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, [3], 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, [4], 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, [4], 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, [1,2], 0.50, 0.030, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, [1,2], 0.25, 0.030, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, [1,2], 0.50, 0.030, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, [1,2], 0.75, 0.030, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, [2,3], 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, [2,3], 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, [2,3], 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, [2,3], 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, [3,4], 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, [3,4], 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, [3,4], 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, [3,4], 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Supplied rounded public references" begin
    for row in PUBLIC_ROWS
        T, P, ix, x1, k, rho, Z, A, H, S = row
        x = length(ix) == 1 ? [1.0] : [x1, 1.0-x1]
        K = length(ix) == 1 ? zeros(1,1) : [0.0 k; k 0.0]
        s = evaluate_state(T, P, x, SEG[ix], SIG[ix], EPS[ix], MM[ix], K, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=2e-3, atol=0.02)
        @test isapprox(s.Z, Z; rtol=2e-3, atol=1e-4)
        @test isapprox(s.Ares_J_mol, A; rtol=2e-3, atol=0.04)
        @test isapprox(s.Hres_J_mol, H; rtol=2e-3, atol=0.15)
        @test isapprox(s.Sres_J_mol_K, S; rtol=2e-3, atol=0.004)
        fixed = evaluate_pressure(T, s.rho_mol_m3, x, SEG[ix], SIG[ix], EPS[ix], K)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=3e-6)
    end
end

@testset "Thermodynamic derivatives and conventions" begin
    T, P = 310.0, 4e6
    x = [0.4, 0.6]
    m, sig, eps, mass = SEG[[2,3]], SIG[[2,3]], EPS[[2,3]], MM[[2,3]]
    K = [0.0 0.017; 0.017 0.0]
    s = evaluate_state(T, P, x, m, sig, eps, mass, K, "stable")
    @test s.converged
    rho = s.rho_mol_m3
    h = rho * 1e-5
    ap = evaluate_pressure(T, rho+h, x, m, sig, eps, K).Ares_J_mol
    am = evaluate_pressure(T, rho-h, x, m, sig, eps, K).Ares_J_mol
    @test isapprox(s.Z, 1.0 + rho*(ap-am)/(2h*R*T); rtol=2e-7, atol=2e-7)

    dt = 1e-3
    arplus = evaluate_pressure(T+dt, rho, x, m, sig, eps, K).Ares_J_mol/(R*(T+dt))
    arminus = evaluate_pressure(T-dt, rho, x, m, sig, eps, K).Ares_J_mol/(R*(T-dt))
    derivative = (arplus-arminus)/(2dt)
    @test isapprox(s.Hres_J_mol, R*T*(-T*derivative+s.Z-1); rtol=2e-6)
    @test isapprox(s.Sres_J_mol_K,
                   (s.Hres_J_mol-s.Ares_J_mol-R*T*(s.Z-1))/T;
                   rtol=1e-12, atol=1e-11)
    @test isapprox(s.Sres_TP_J_mol_K,
                   s.Sres_J_mol_K+R*log(s.Z); rtol=1e-12)
    @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol/(R*T);
                   rtol=1e-11, atol=1e-11)

    # Independent chemical-potential differences vary component mole amounts
    # at constant volume; this checks composition derivatives and their projection.
    function total_residual(n)
        N = sum(n)
        result = evaluate_pressure(T, rho*N, n./N, m, sig, eps, K)
        return N*result.Ares_J_mol
    end
    dn = 1e-6
    for i in 1:2
        np, nm = copy(x), copy(x)
        np[i] += dn
        nm[i] -= dn
        mu = (total_residual(np)-total_residual(nm))/(2dn*R*T)
        @test isapprox(mu, s.lnphi[i]+log(s.Z); rtol=3e-6, atol=3e-6)
    end

    z = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.7], [150.0], zeros(1,1))
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0

    # Parameter permutation must only permute component fugacities.
    perm = [2,1]
    t = evaluate_state(T, P, x[perm], m[perm], sig[perm], eps[perm],
                       mass[perm], K[perm,perm], "stable")
    @test t.converged
    @test isapprox(t.rho_mol_m3, rho; rtol=1e-10)
    @test isapprox(t.lnphi, s.lnphi[perm]; rtol=1e-9, atol=1e-9)
end

@testset "Coexistence" begin
    ix = [3,4]
    T = 330.0
    x = [0.5,0.5]
    K = zeros(2,2)
    b = bubble_point(T, x, SEG[ix], SIG[ix], EPS[ix], MM[ix], K)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        L = evaluate_state(T, b.P_Pa, x, SEG[ix], SIG[ix], EPS[ix], MM[ix], K, "liquid")
        V = evaluate_state(T, b.P_Pa, b.y_vapor, SEG[ix], SIG[ix], EPS[ix], MM[ix], K, "vapor")
        @test L.converged && V.converged
        @test maximum(abs.(log.(x)+L.lnphi-log.(b.y_vapor)-V.lnphi)) < 1e-5
        @test isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-5)
        @test isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-5)
    end

    pure = bubble_point(150.0, [1.0], SEG[[2]], SIG[[2]], EPS[[2]], MM[[2]], zeros(1,1))
    @test pure.converged
    if pure.converged
        L = evaluate_state(150.0, pure.P_Pa, [1.0], SEG[[2]], SIG[[2]],
                           EPS[[2]], MM[[2]], zeros(1,1), "liquid")
        V = evaluate_state(150.0, pure.P_Pa, [1.0], SEG[[2]], SIG[[2]],
                           EPS[[2]], MM[[2]], zeros(1,1), "vapor")
        @test isapprox(L.lnphi[1], V.lnphi[1]; atol=1e-5)
    end
    endpoint = bubble_point(150.0, [1.0,0.0], SEG[[2,3]], SIG[[2,3]],
                           EPS[[2,3]], MM[[2,3]], zeros(2,2))
    @test endpoint.converged
    if endpoint.converged && pure.converged
        @test endpoint.y_vapor == [1.0,0.0]
        @test isapprox(endpoint.P_Pa, pure.P_Pa; rtol=1e-10)
    end
    above = bubble_point(500.0, [1.0], SEG[[2]], SIG[[2]], EPS[[2]], MM[[2]], zeros(1,1))
    @test !above.converged
end

@testset "Input rejection" begin
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, [1.0], [1.0],
                                                 [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], [1.0],
                                                 [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.8], [1.0],
                                                 [3.7], [150.0], zeros(1,1))
    @test_throws DimensionMismatch evaluate_pressure(300.0, 100.0, [1.0],
                                                     [1.0], [3.7,3.8],
                                                     [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5,0.5],
                                                 [1.0,2.0], [3.7,3.8],
                                                 [150.0,200.0], [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0], [1.0],
                                              [3.7], [150.0], [16.0],
                                              zeros(1,1), "stable")
end