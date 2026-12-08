using Test
using PCSAFT

const ZERO1 = zeros(1, 1)

@testset "Input validation and zero density" begin
    m, s, e = [1.0], [3.7039], [150.03]
    q = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, ZERO1)
    @test q.converged
    @test q.P_Pa == 0.0
    @test q.Z == 1.0
    @test q.Ares_J_mol == 0.0
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, s, e, ZERO1)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, ZERO1)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.8], m, s, e, ZERO1)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, [1.0], [1.0, 2.0], s, e, ZERO1)
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0], m, s, e, [16.0], ZERO1, "stable")
end

@testset "Hard-sphere analytic limit" begin
    T = 300.0
    eta = 0.25
    sigma = 3.7
    d = 0.88 * sigma
    rho = eta / ((pi / 6.0) * NA * 1.0e-30 * d^3)
    q = evaluate_pressure(T, rho, [1.0], [1.0], [sigma], [0.0], ZERO1)
    expected_a = (4.0 * eta - 3.0 * eta^2) / (1.0 - eta)^2
    expected_z = (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3
    @test q.Ares_J_mol / (R * T) ≈ expected_a rtol=1.0e-12
    @test q.Z ≈ expected_z rtol=1.0e-12
end

@testset "Thermodynamic derivatives and permutation invariance" begin
    T, P = 310.0, 3.0e6
    x = [0.35, 0.65]
    m, sigma, energy = [1.0, 2.002], [3.7039, 3.6184], [150.03, 208.11]
    mass = [16.0425, 44.0956]
    kij = [0.0 0.02; 0.02 0.0]
    q = evaluate_state(T, P, x, m, sigma, energy, mass, kij, "vapor")
    @test q.converged
    rho = q.rho_mol_m3
    h = rho * 1.0e-5
    ap = evaluate_pressure(T, rho + h, x, m, sigma, energy, kij).Ares_J_mol
    am = evaluate_pressure(T, rho - h, x, m, sigma, energy, kij).Ares_J_mol
    @test 1.0 + rho * (ap - am) / (2.0 * h * R * T) ≈ q.Z rtol=2.0e-8

    dt = 0.001
    atp = evaluate_pressure(T + dt, rho, x, m, sigma, energy, kij).Ares_J_mol
    atm = evaluate_pressure(T - dt, rho, x, m, sigma, energy, kij).Ares_J_mol
    @test -(atp - atm) / (2.0 * dt) ≈ q.Sres_J_mol_K rtol=2.0e-7
    @test q.Hres_J_mol ≈
          q.Ares_J_mol + T * q.Sres_J_mol_K + R * T * (q.Z - 1.0) rtol=1.0e-12
    @test q.Gres_J_mol ≈ q.Hres_J_mol - T * q.Sres_TP_J_mol_K rtol=1.0e-12
    @test sum(x .* q.lnphi) ≈ q.Gres_J_mol / (R * T) atol=1.0e-12

    # Differentiate the extensive residual Helmholtz energy with respect
    # to component mole number at fixed temperature, volume, and other n.
    dn = 1.0e-6
    for i in 1:2
        np, nm = copy(x), copy(x)
        np[i] += dn
        nm[i] -= dn
        tp, tm = sum(np), sum(nm)
        fp = tp * evaluate_pressure(T, rho * tp, np ./ tp,
                                    m, sigma, energy, kij).Ares_J_mol / (R * T)
        fm = tm * evaluate_pressure(T, rho * tm, nm ./ tm,
                                    m, sigma, energy, kij).Ares_J_mol / (R * T)
        @test (fp - fm) / (2.0 * dn) ≈ q.lnphi[i] + log(q.Z) atol=2.0e-8
    end

    rev = [2, 1]
    qr = evaluate_state(T, P, x[rev], m[rev], sigma[rev], energy[rev],
                        mass[rev], kij[rev, rev], "vapor")
    @test qr.rho_mol_m3 ≈ q.rho_mol_m3 rtol=1.0e-10
    @test qr.lnphi[rev] ≈ q.lnphi rtol=1.0e-10
end

@testset "Twenty supplied public states" begin
    # Only validation data: no public state data are used by the EOS.
    masses = [28.0134, 16.0425, 44.0956, 86.1754]
    segments = [1.2414, 1.0, 2.0020, 3.0576]
    sigmas = [3.2992, 3.7039, 3.6184, 3.7983]
    energies = [89.223, 150.030, 208.110, 236.770]

    # (component indices, T, P, x1, kij, rho, Ares, Hres, Sres)
    rows = [
        ([1], 298.15, 1e6, 1.0, 0.0, 404.64, -7.9182, -68.22, -0.1768),
        ([1], 298.15, 1e7, 1.0, 0.0, 4062.73, -50.5755, -608.18, -1.8113),
        ([2], 298.15, 1e6, 1.0, 0.0, 411.07, -46.8815, -163.74, -0.2367),
        ([2], 298.15, 1e7, 1.0, 0.0, 4815.90, -478.8895, -1693.05, -2.7223),
        ([3], 423.15, 1e6, 1.0, 0.0, 301.06, -199.8159, -615.21, -0.5170),
        ([3], 423.15, 1e7, 1.0, 0.0, 5864.61, -2836.5004, -8681.56, -9.5284),
        ([4], 548.15, 1e6, 1.0, 0.0, 243.31, -462.6493, -1444.48, -0.9745),
        ([4], 548.15, 1e7, 1.0, 0.0, 4475.52, -5208.2323, -17111.90, -17.4778),
        ([1,2], 298.15, 2e6, 0.5, 0.03, 822.09, -47.8709, -216.35, -0.4103),
        ([1,2], 298.15, 8e6, 0.25, 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
        ([1,2], 298.15, 8e6, 0.5, 0.03, 3431.49, -177.2957, -837.18, -1.7182),
        ([1,2], 298.15, 8e6, 0.75, 0.03, 3333.73, -103.8937, -651.16, -1.5698),
        ([2,3], 423.15, 2e6, 0.5, 0.0, 596.37, -169.1060, -580.44, -0.5830),
        ([2,3], 423.15, 8e6, 0.25, 0.0, 3259.66, -1287.0971, -4100.81, -4.1349),
        ([2,3], 423.15, 8e6, 0.5, 0.0, 2751.76, -706.2933, -2441.60, -2.6569),
        ([2,3], 423.15, 8e6, 0.75, 0.0, 2483.84, -339.8320, -1374.14, -1.7414),
        ([3,4], 548.15, 2e6, 0.5, 0.0, 491.64, -512.7661, -1676.75, -1.2304),
        ([3,4], 548.15, 8e6, 0.25, 0.0, 3525.82, -3623.4371, -11748.81, -10.6481),
        ([3,4], 548.15, 8e6, 0.5, 0.0, 2820.63, -2363.0848, -7785.79, -6.7525),
        ([3,4], 548.15, 8e6, 0.75, 0.0, 2363.49, -1472.5881, -5068.77, -4.4211),
    ]
    for row in rows
        ids, T, P, x1, interaction, rho, a, h, s = row
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        k = length(ids) == 1 ? zeros(1, 1) :
            [0.0 interaction; interaction 0.0]
        q = evaluate_state(T, P, x, segments[ids], sigmas[ids],
                           energies[ids], masses[ids], k, "stable")
        @test q.converged
        @test q.rho_mol_m3 ≈ rho rtol=5.0e-4
        @test q.Ares_J_mol ≈ a rtol=1.0e-3 atol=0.03
        @test q.Hres_J_mol ≈ h rtol=1.0e-3 atol=0.1
        @test q.Sres_J_mol_K ≈ s rtol=2.0e-3 atol=0.001
    end
end

@testset "Binary bubble equilibrium" begin
    T = 298.15
    x = [0.5, 0.5]
    m, sigma, energy = [2.002, 3.0576], [3.6184, 3.7983], [208.11, 236.77]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    b = bubble_point(T, x, m, sigma, energy, mass, kij)
    @test b.converged
    if b.converged
        @test sum(b.y_vapor) ≈ 1.0 atol=1.0e-14
        @test all(b.y_vapor .> 0.0)
        l = evaluate_state(T, b.P_Pa, x, m, sigma, energy, mass, kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, energy, mass, kij, "vapor")
        @test l.converged && v.converged
        @test l.rho_mol_m3 ≈ b.rho_liquid_mol_m3 rtol=1.0e-6
        @test v.rho_mol_m3 ≈ b.rho_vapor_mol_m3 rtol=1.0e-6
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(b.y_vapor) .- v.lnphi)) < 2.0e-6
    end
end