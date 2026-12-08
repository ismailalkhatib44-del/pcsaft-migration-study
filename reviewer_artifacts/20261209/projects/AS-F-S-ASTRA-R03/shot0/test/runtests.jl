using Test
using PCSAFT

@testset "Input validation and limits" begin
    k = zeros(1, 1)
    z = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.7], [150.0], k)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0

    @test_throws DomainError evaluate_pressure(
        0.0, 100.0, [1.0], [1.0], [3.7], [150.0], k)
    @test_throws DomainError evaluate_pressure(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0], k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.2, 0.3], [1.0, 2.0],
        [3.7, 3.8], [150.0, 200.0], zeros(2, 2))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 2.0],
        [3.7, 3.8], [150.0, 200.0], [0.0 0.1; 0.2 0.0])
    @test_throws DomainError evaluate_state(
        300.0, 0.0, [1.0], [1.0], [3.7], [150.0], [16.0], k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [1.0], [1.0], [3.7], [150.0], [16.0], k, "unknown")

    # With m=1 and epsilon=0 the model is exactly a hard-sphere fluid.
    rho = 5000.0
    hs = evaluate_pressure(300.0, rho, [1.0], [1.0], [3.7], [0.0], k)
    eta = pi / 6.0 * rho * N_A * 1.0e-30 * (0.88 * 3.7)^3
    zcs = (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3
    @test isapprox(hs.Z, zcs; rtol=2.0e-12)
end

@testset "Thermodynamic identities and permutation" begin
    T, rho = 330.0, 3500.0
    x = [0.35, 0.65]
    m = [1.0, 2.002]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    kij = [0.0 0.025; 0.025 0.0]
    s = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    h = 0.01 * rho / 100.0
    ap = evaluate_pressure(T, rho + h, x, m, sigma, epsilon, kij).Ares_J_mol
    am = evaluate_pressure(T, rho - h, x, m, sigma, epsilon, kij).Ares_J_mol
    zfd = 1.0 + rho * (ap - am) / (2.0 * h * R * T)
    @test isapprox(s.Z, zfd; rtol=3.0e-7)

    state = evaluate_state(T, s.P_Pa, x, m, sigma, epsilon, mass, kij, "stable")
    @test state.converged
    @test isapprox(state.P_Pa, state.rho_mol_m3 * R * T * state.Z; rtol=1e-13)
    @test isapprox(state.Ures_J_mol,
                   state.Ares_J_mol + T * state.Sres_J_mol_K; atol=1e-9)
    @test isapprox(state.Gres_J_mol,
                   state.Hres_J_mol - T * state.Sres_TP_J_mol_K; atol=1e-9)
    @test isapprox(sum(x .* state.lnphi),
                   state.Gres_J_mol / (R * T); atol=1e-11)

    ix = [2, 1]
    reversed = evaluate_state(T, s.P_Pa, x[ix], m[ix], sigma[ix],
                              epsilon[ix], mass[ix], kij[ix, ix], "stable")
    @test reversed.converged
    @test isapprox(reversed.rho_mol_m3, state.rho_mol_m3; rtol=1e-10)
    @test isapprox(reversed.lnphi[ix], state.lnphi; rtol=1e-10, atol=1e-11)

    # Splitting an identical species into two labels changes no properties.
    pure = evaluate_pressure(300.0, 2000.0, [1.0], [1.7], [3.6],
                             [190.0], zeros(1, 1))
    split = evaluate_pressure(300.0, 2000.0, [0.2, 0.8], [1.7, 1.7],
                              [3.6, 3.6], [190.0, 190.0], zeros(2, 2))
    @test isapprox(pure.Z, split.Z; rtol=1e-12)
    @test isapprox(pure.Ares_J_mol, split.Ares_J_mol; rtol=1e-12)
end

@testset "Subcritical density branches" begin
    args = ([1.0], [1.0], [3.7039], [150.03], [16.0425], zeros(1, 1))
    v = evaluate_state(150.0, 1.0e6, args..., "vapor")
    l = evaluate_state(150.0, 1.0e6, args..., "liquid")
    s = evaluate_state(150.0, 1.0e6, args..., "stable")
    @test v.converged && l.converged && s.converged
    @test l.rho_mol_m3 > v.rho_mol_m3
    @test isapprox(s.Gres_J_mol, min(v.Gres_J_mol, l.Gres_J_mol); atol=1e-6)
    @test isapprox(v.lnphi[1], v.Gres_J_mol / (R * 150.0); atol=1e-12)
end

@testset "Twenty supplied public reference rows" begin
    m_all = [1.2414, 1.0000, 2.0020, 3.0576]
    sigma_all = [3.2992, 3.7039, 3.6184, 3.7983]
    epsilon_all = [89.223, 150.030, 208.110, 236.770]
    mass_all = [28.0134, 16.0425, 44.0956, 86.1754]
    # T, P, component indices, x1, kij, rho, Z, Ares, Hres, Sres(T,rho).
    # These rows are validation data only; the implementation does not use them.
    rows = [
        (298.15, 1e6, (1,), 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
        (298.15, 1e7, (1,), 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
        (298.15, 1e6, (2,), 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
        (298.15, 1e7, (2,), 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
        (423.15, 1e6, (3,), 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
        (423.15, 1e7, (3,), 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
        (548.15, 1e6, (4,), 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
        (548.15, 1e7, (4,), 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
        (298.15, 2e6, (1, 2), 0.50, 0.030, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
        (298.15, 8e6, (1, 2), 0.25, 0.030, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
        (298.15, 8e6, (1, 2), 0.50, 0.030, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
        (298.15, 8e6, (1, 2), 0.75, 0.030, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
        (423.15, 2e6, (2, 3), 0.50, 0.000, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
        (423.15, 8e6, (2, 3), 0.25, 0.000, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
        (423.15, 8e6, (2, 3), 0.50, 0.000, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
        (423.15, 8e6, (2, 3), 0.75, 0.000, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
        (548.15, 2e6, (3, 4), 0.50, 0.000, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
        (548.15, 8e6, (3, 4), 0.25, 0.000, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
        (548.15, 8e6, (3, 4), 0.50, 0.000, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
        (548.15, 8e6, (3, 4), 0.75, 0.000, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
    ]
    for row in rows
        T, P, ids_tuple, x1, interaction = row[1:5]
        ids = collect(ids_tuple)
        n = length(ids)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = kij[2, 1] = interaction
        end
        state = evaluate_state(
            T, P, x, m_all[ids], sigma_all[ids], epsilon_all[ids],
            mass_all[ids], kij, "stable"
        )
        @test state.converged
        @test isapprox(state.rho_mol_m3, row[6]; rtol=0.002, atol=0.02)
        @test isapprox(state.Z, row[7]; rtol=0.002, atol=0.00008)
        @test isapprox(state.Ares_J_mol, row[8]; rtol=0.003, atol=0.003)
        @test isapprox(state.Hres_J_mol, row[9]; rtol=0.003, atol=0.03)
        @test isapprox(state.Sres_J_mol_K, row[10]; rtol=0.005, atol=0.0005)
    end
end

@testset "Binary bubble equilibrium" begin
    T = 300.0
    x = [0.4, 0.6]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    bubble = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(T, bubble.P_Pa, x, m, sigma, epsilon,
                                mass, kij, "liquid")
        vapor = evaluate_state(T, bubble.P_Pa, bubble.y_vapor, m,
                               sigma, epsilon, mass, kij, "vapor")
        @test liquid.converged && vapor.converged
        mismatch = log.(x) .+ liquid.lnphi .-
                   log.(bubble.y_vapor) .- vapor.lnphi
        @test maximum(abs, mismatch) < 1.0e-5
    end
end