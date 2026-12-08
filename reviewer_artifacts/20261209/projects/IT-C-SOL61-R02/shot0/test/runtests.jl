using Test
using TitanPCSAFT

const components = (
    N2=(m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    CH4=(m=1.0, sigma=3.7039, epsilon=150.030, mass=16.0425),
    propane=(m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    hexane=(m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function pure_state(c, T, P)
    return evaluate_state(T, P, [1.0], [c.m], [c.sigma], [c.epsilon],
                          [c.mass], zeros(1, 1), "stable")
end

@testset "Frozen public pure references" begin
    # References are rounded display values, not computation inputs.
    references = (
        (components.N2, 298.15, 1.0e6, 404.64, -7.9182, -68.22, -0.1768),
        (components.N2, 298.15, 1.0e7, 4062.73, -50.5755, -608.18, -1.8113),
        (components.CH4, 298.15, 1.0e6, 411.07, -46.8815, -163.74, -0.2367),
        (components.CH4, 298.15, 1.0e7, 4815.90, -478.8895, -1693.05, -2.7223),
        (components.propane, 423.15, 1.0e6, 301.06, -199.8159, -615.21, -0.5170),
        (components.propane, 423.15, 1.0e7, 5864.61, -2836.5004, -8681.56, -9.5284),
        (components.hexane, 548.15, 1.0e6, 243.31, -462.6493, -1444.48, -0.9745),
        (components.hexane, 548.15, 1.0e7, 4475.52, -5208.2323, -17111.90, -17.4778)
    )
    for (c, T, P, rho, A, H, S) in references
        state = pure_state(c, T, P)
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=0.004)
        @test isapprox(state.Ares_J_mol, A; rtol=0.006, atol=0.05)
        @test isapprox(state.Hres_J_mol, H; rtol=0.006, atol=0.1)
        @test isapprox(state.Sres_J_mol_K, S; rtol=0.006, atol=0.003)
        @test isapprox(P, state.rho_mol_m3 * R * T * state.Z; rtol=1.0e-8)
        @test isapprox(state.Sres_J_mol_K,
                       (state.Hres_J_mol - state.Ares_J_mol -
                        R * T * (state.Z - 1.0)) / T; atol=1.0e-10)
    end
end

@testset "Frozen public mixture references" begin
    references = (
        (components.N2, components.CH4, 0.03, 298.15, 2.0e6, 0.50, 822.09, -47.8709, -216.35, -0.4103),
        (components.N2, components.CH4, 0.03, 298.15, 8.0e6, 0.25, 3561.67, -269.2326, -1067.81, -1.8976),
        (components.N2, components.CH4, 0.03, 298.15, 8.0e6, 0.50, 3431.49, -177.2957, -837.18, -1.7182),
        (components.N2, components.CH4, 0.03, 298.15, 8.0e6, 0.75, 3333.73, -103.8937, -651.16, -1.5698),
        (components.CH4, components.propane, 0.0, 423.15, 2.0e6, 0.50, 596.37, -169.1060, -580.44, -0.5830),
        (components.CH4, components.propane, 0.0, 423.15, 8.0e6, 0.25, 3259.66, -1287.0971, -4100.81, -4.1349),
        (components.CH4, components.propane, 0.0, 423.15, 8.0e6, 0.50, 2751.76, -706.2933, -2441.60, -2.6569),
        (components.CH4, components.propane, 0.0, 423.15, 8.0e6, 0.75, 2483.84, -339.8320, -1374.14, -1.7414),
        (components.propane, components.hexane, 0.0, 548.15, 2.0e6, 0.50, 491.64, -512.7661, -1676.75, -1.2304),
        (components.propane, components.hexane, 0.0, 548.15, 8.0e6, 0.25, 3525.82, -3623.4371, -11748.81, -10.6481),
        (components.propane, components.hexane, 0.0, 548.15, 8.0e6, 0.50, 2820.63, -2363.0848, -7785.79, -6.7525),
        (components.propane, components.hexane, 0.0, 548.15, 8.0e6, 0.75, 2363.49, -1472.5881, -5068.77, -4.4211)
    )
    for (c1, c2, k, T, P, x1, rho, A, H, S) in references
        state = evaluate_state(T, P, [x1, 1.0 - x1],
                               [c1.m, c2.m], [c1.sigma, c2.sigma],
                               [c1.epsilon, c2.epsilon], [c1.mass, c2.mass],
                               [0.0 k; k 0.0], "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=0.004)
        @test isapprox(state.Ares_J_mol, A; rtol=0.006, atol=0.05)
        @test isapprox(state.Hres_J_mol, H; rtol=0.006, atol=0.1)
        @test isapprox(state.Sres_J_mol_K, S; rtol=0.006, atol=0.003)
    end
end

@testset "Thermodynamic identities and explicit parameters" begin
    T = 315.0
    rho = 1700.0
    x = [0.37, 0.63]
    m = [1.18, 2.37]
    sigma = [3.42, 3.85]
    epsilon = [122.0, 231.0]
    masses = [21.0, 61.0]
    kij = [0.0 0.017; 0.017 0.0]
    fixed = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    @test fixed.converged
    state = evaluate_state(T, fixed.P_Pa, x, m, sigma, epsilon,
                           masses, kij, "vapor")
    @test state.converged
    @test isapprox(state.rho_mol_m3, rho; rtol=1.0e-8)

    h = rho * 1.0e-4
    plus = evaluate_pressure(T, rho + h, x, m, sigma, epsilon, kij)
    minus = evaluate_pressure(T, rho - h, x, m, sigma, epsilon, kij)
    numeric_Z = 1.0 + rho * (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * h * R * T)
    @test isapprox(fixed.Z, numeric_Z; rtol=1.0e-6, atol=1.0e-7)

    hT = T * 1.0e-4
    plusT = evaluate_pressure(T + hT, rho, x, m, sigma, epsilon, kij)
    minusT = evaluate_pressure(T - hT, rho, x, m, sigma, epsilon, kij)
    numeric_S = -(plusT.Ares_J_mol - minusT.Ares_J_mol) / (2.0 * hT)
    @test isapprox(state.Sres_J_mol_K, numeric_S; rtol=1.0e-6, atol=1.0e-6)

    # Differentiate extensive residual Helmholtz energy at fixed T,V,n_j.
    volume = 1.0 / rho
    hn = 1.0e-5
    for i in 1:2
        np = copy(x)
        nm = copy(x)
        np[i] += hn
        nm[i] -= hn
        Np = sum(np)
        Nm = sum(nm)
        Ap = evaluate_pressure(T, Np / volume, np ./ Np, m, sigma, epsilon, kij).Ares_J_mol
        Am = evaluate_pressure(T, Nm / volume, nm ./ Nm, m, sigma, epsilon, kij).Ares_J_mol
        numeric_mu = (Np * Ap - Nm * Am) / (2.0 * hn * R * T)
        @test isapprox(state.lnphi[i] + log(state.Z), numeric_mu;
                       rtol=2.0e-6, atol=2.0e-6)
    end

    permuted = evaluate_pressure(T, rho, reverse(x), reverse(m),
                                 reverse(sigma), reverse(epsilon),
                                 kij[[2, 1], [2, 1]])
    @test isapprox(permuted.P_Pa, fixed.P_Pa; rtol=1.0e-12)
    @test isapprox(permuted.Ares_J_mol, fixed.Ares_J_mol; rtol=1.0e-12)

    dilute = evaluate_pressure(T, 1.0e-5, x, m, sigma, epsilon, kij)
    @test dilute.converged
    @test abs(dilute.Z - 1.0) < 1.0e-7
    @test abs(dilute.Ares_J_mol) < 1.0e-3
end

@testset "Titan vapor/liquid roots and bubble point" begin
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    V = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "vapor")
    L = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "liquid")
    @test V.converged && L.converged
    @test L.rho_mol_m3 > V.rho_mol_m3
    stable = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "stable")
    gV = sum(x .* V.lnphi)
    gL = sum(x .* L.lnphi)
    @test isapprox(sum(x .* stable.lnphi), min(gV, gL); atol=1.0e-8)

    bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test all(v -> 0.0 < v < 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(110.0, bubble.P_Pa, x, m, sigma, epsilon,
                                masses, kij, "liquid")
        vapor = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                               m, sigma, epsilon, masses, kij, "vapor")
        residuals = log.(x) .+ liquid.lnphi .-
                    log.(bubble.y_vapor) .- vapor.lnphi
        @test maximum(abs.(residuals)) < 1.0e-6
        @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1.0e-7)
        @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1.0e-7)
    end
end

@testset "Input rejection" begin
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, [1.0],
                                                 [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.4, 0.4],
                                                 [1.0, 1.2], [3.7, 3.3],
                                                 [150.0, 90.0], zeros(2, 2))
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5, 0.5],
                                                 [1.0], [3.7, 3.3],
                                                 [150.0, 90.0], zeros(2, 2))
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5, 0.5],
                                                 [1.0, 1.2], [3.7, 3.3],
                                                 [150.0, 90.0], [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0],
                                              [1.0], [3.7], [150.0],
                                              [16.0], zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0],
                                              [1.0], [3.7], [150.0],
                                              [16.0], zeros(1, 1), "unknown")
    @test_throws DomainError evaluate_pressure(300.0, 1.0e9, [1.0],
                                                [1.0], [3.7], [150.0], zeros(1, 1))
end