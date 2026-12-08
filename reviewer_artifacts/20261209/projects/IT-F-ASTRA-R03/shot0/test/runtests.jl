using Test
using TitanPCSAFT

# Supplied public reference rows are validation data only. Production source
# neither loads this file nor recognizes component names or reference cases.
const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
)

# component indices, T/K, P/Pa, x1, kij, rho, Z, Ares, Hres, Sres(T,rho)
const PUBLIC_ROWS = (
    ((1,), 298.15, 1e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1,2), 298.15, 2e6, 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1,2), 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1,2), 298.15, 8e6, 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1,2), 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2,3), 423.15, 2e6, 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2,3), 423.15, 8e6, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2,3), 423.15, 8e6, 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2,3), 423.15, 8e6, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3,4), 548.15, 2e6, 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3,4), 548.15, 8e6, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3,4), 548.15, 8e6, 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3,4), 548.15, 8e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
)

@testset "Supplied public references" begin
    for row in PUBLIC_ROWS
        ids, T, P, x1, k, rho, Z, A, H, S = row
        c = [COMPONENTS[i] for i in ids]
        x = length(c) == 1 ? [1.0] : [x1, 1 - x1]
        m = [q.m for q in c]
        sigma = [q.sigma for q in c]
        energy = [q.epsilon for q in c]
        mass = [q.mass for q in c]
        K = length(c) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
        s = evaluate_state(T, P, x, m, sigma, energy, mass, K, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=5e-4, atol=0.03)
        @test isapprox(s.Z, Z; atol=2e-4)
        @test isapprox(s.Ares_J_mol, A; rtol=2e-3, atol=0.08)
        @test isapprox(s.Hres_J_mol, H; rtol=2e-3, atol=0.2)
        @test isapprox(s.Sres_J_mol_K, S; rtol=3e-3, atol=0.004)
    end
end

@testset "Thermodynamic identities and ordering" begin
    T, P = 298.15, 8e6
    x = [0.3, 0.7]
    m = [1.2414, 1.0]
    sig = [3.2992, 3.7039]
    en = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    K = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(T, P, x, m, sig, en, mass, K, "stable")
    q = evaluate_pressure(T, s.rho_mol_m3, x, m, sig, en, K)
    @test isapprox(q.P_Pa, P; rtol=1e-8)
    @test isapprox(q.Z, s.Z; rtol=1e-12)
    @test isapprox(s.Hres_J_mol,
                   s.Ares_J_mol + T*s.Sres_J_mol_K + R*T*(s.Z-1);
                   atol=1e-8)
    @test isapprox(s.Gres_J_mol,
                   s.Hres_J_mol - T*s.Sres_PT_J_mol_K; atol=1e-8)
    @test isapprox(s.Gres_J_mol, R*T*sum(x .* s.lnphi); atol=1e-8)

    rho = s.rho_mol_m3
    dr = rho * 1e-5
    ap = evaluate_pressure(T, rho+dr, x, m, sig, en, K).Ares_J_mol
    am = evaluate_pressure(T, rho-dr, x, m, sig, en, K).Ares_J_mol
    @test isapprox(1 + rho*(ap-am)/(2dr*R*T), s.Z; atol=2e-7)

    dt = T * 1e-5
    ap = evaluate_pressure(T+dt, rho, x, m, sig, en, K).Ares_J_mol
    am = evaluate_pressure(T-dt, rho, x, m, sig, en, K).Ares_J_mol
    @test isapprox(-(ap-am)/(2dt), s.Sres_J_mol_K; atol=2e-6)

    # Partial derivative of total residual Helmholtz energy at fixed T,V.
    dn = 1e-5
    for k in 1:2
        np, nm = copy(x), copy(x)
        np[k] += dn
        nm[k] -= dn
        fp = (1+dn) * evaluate_pressure(
            T, rho*(1+dn), np ./ (1+dn), m, sig, en, K).Ares_J_mol
        fm = (1-dn) * evaluate_pressure(
            T, rho*(1-dn), nm ./ (1-dn), m, sig, en, K).Ares_J_mol
        @test isapprox((fp-fm)/(2dn*R*T), s.mu_res_over_RT[k]; atol=2e-6)
    end

    rev = [2, 1]
    sr = evaluate_state(T, P, x[rev], m[rev], sig[rev], en[rev],
                        mass[rev], K[rev, rev], "stable")
    @test isapprox(sr.rho_mol_m3, rho; rtol=1e-10)
    @test isapprox(sr.lnphi[rev], s.lnphi; atol=1e-10)

    ideal = evaluate_pressure(T, 0.0, x, m, sig, en, K)
    @test ideal.P_Pa == 0
    @test ideal.Z == 1
    @test ideal.Ares_J_mol == 0
    dilute = evaluate_pressure(T, 1e-7, x, m, sig, en, K)
    @test abs(dilute.Z - 1) < 1e-8
end

@testset "Vapor-liquid equilibrium" begin
    m = [1.2414, 1.0]
    sig = [3.2992, 3.7039]
    en = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    K = [0.0 0.03; 0.03 0.0]
    for (T, x) in ((110.0, [0.2, 0.8]), (120.0, [0.5, 0.5]))
        b = bubble_point(T, x, m, sig, en, mass, K)
        @test b.converged
        if b.converged
            @test b.P_Pa > 0
            @test isapprox(sum(b.y_vapor), 1.0; atol=1e-13)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
            l = evaluate_state(T, b.P_Pa, x, m, sig, en, mass, K, "liquid")
            v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sig, en, mass, K, "vapor")
            @test maximum(abs.(log.(x) .+ l.lnphi .-
                                log.(b.y_vapor) .- v.lnphi)) < 1e-6
        end
    end
    endpoint = bubble_point(110.0, [0.0, 1.0], m, sig, en, mass, K)
    @test endpoint.converged
    @test endpoint.y_vapor == [0.0, 1.0]

    l = evaluate_state(90.0, 1.5e5, [0.2, 0.8], m, sig, en, mass, K, "liquid")
    v = evaluate_state(90.0, 1.5e5, [0.2, 0.8], m, sig, en, mass, K, "vapor")
    @test l.rho_mol_m3 > v.rho_mol_m3
end

@testset "Input rejection" begin
    @test_throws ArgumentError evaluate_pressure(
        0.0, 1.0, [1.0], [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.2, 0.2], [1.0,1.0], [3.7,3.7],
        [150.0,150.0], zeros(2,2))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5,0.5], [1.0,1.0], [3.7,3.7],
        [150.0,150.0], [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], [1.0], [3.7], [150.0], [16.0], zeros(1,1), "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], [1.0], [3.7], [150.0], [16.0], zeros(1,1), "unknown")
end