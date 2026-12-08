using Test
using TitanPCSAFT

const RG = 8.31446261815324

const nitrogen = (m = 1.2414, sigma = 3.2992, epsilon = 89.223, mass = 28.0134)
const methane = (m = 1.0000, sigma = 3.7039, epsilon = 150.030, mass = 16.0425)
const propane = (m = 2.0020, sigma = 3.6184, epsilon = 208.110, mass = 44.0956)
const hexane = (m = 3.0576, sigma = 3.7983, epsilon = 236.770, mass = 86.1754)

function parameters(components, k = 0.0)
    m = [c.m for c in components]
    sigma = [c.sigma for c in components]
    epsilon = [c.epsilon for c in components]
    mass = [c.mass for c in components]
    kij = zeros(length(m), length(m))
    if length(m) == 2
        kij[1, 2] = kij[2, 1] = k
    end
    return m, sigma, epsilon, mass, kij
end

@testset "Published public reference states" begin
    # Each tuple contains components, interaction, T, P, composition,
    # molar density, total Z, residual A, residual H and residual S.
    rows = [
        ((nitrogen,), 0.0, 298.15, 1.0e6, [1.0],
         404.64, 0.9969, -7.9182, -68.22, -0.1768),
        ((methane,), 0.0, 298.15, 1.0e7, [1.0],
         4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
        ((propane,), 0.0, 423.15, 1.0e7, [1.0],
         5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
        ((hexane,), 0.0, 548.15, 1.0e7, [1.0],
         4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
        ((nitrogen, methane), 0.03, 298.15, 8.0e6, [0.5, 0.5],
         3431.49, 0.9405, -177.2957, -837.18, -1.7182),
        ((methane, propane), 0.0, 423.15, 8.0e6, [0.25, 0.75],
         3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
        ((propane, hexane), 0.0, 548.15, 8.0e6, [0.75, 0.25],
         2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
    ]

    for (components, k, T, P, x, rho, Z, A, H, S) in rows
        m, sigma, epsilon, mass, kij = parameters(components, k)
        state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol = 5e-4, atol = 0.02)
        @test isapprox(state.Z, Z; atol = 3e-4)
        @test isapprox(state.Ares_J_mol, A; rtol = 1e-3, atol = 0.01)
        @test isapprox(state.Hres_J_mol, H; rtol = 1e-3, atol = 0.05)
        @test isapprox(state.Sres_J_mol_K, S; rtol = 1e-3, atol = 0.001)

        direct = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test direct.converged
        @test isapprox(direct.P_Pa, P; rtol = 1e-9)
        @test isapprox(direct.Z, state.Z; rtol = 1e-9)
        @test isapprox(direct.Ares_J_mol, state.Ares_J_mol; atol = 1e-8)
    end
end

@testset "Titan mixture roots and thermodynamic identities" begin
    m, sigma, epsilon, mass, kij = parameters((nitrogen, methane), 0.03)
    T, P = 90.0, 1.5e5
    x = [0.2, 0.8]
    vapor = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "vapor")
    liquid = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "liquid")
    stable = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")

    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    @test stable.rho_mol_m3 in (vapor.rho_mol_m3, liquid.rho_mol_m3)
    for state in (vapor, liquid)
        @test isapprox(P, state.Z * state.rho_mol_m3 * RG * T; rtol = 1e-13)
        @test isapprox(state.Hres_J_mol,
                       state.Ares_J_mol + T * state.Sres_J_mol_K +
                       RG * T * (state.Z - 1.0); atol = 1e-8)
        @test isapprox(sum(x .* state.lnphi),
                       state.Ares_J_mol / (RG * T) + state.Z - 1.0 -
                       log(state.Z); atol = 1e-10)
    end

    swapped = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                             reverse(epsilon), reverse(mass), kij, "liquid")
    @test isapprox(swapped.rho_mol_m3, liquid.rho_mol_m3; rtol = 1e-10)
    @test isapprox(swapped.lnphi, reverse(liquid.lnphi); atol = 1e-8)
end

@testset "Independent finite-difference identities" begin
    m, sigma, epsilon, mass, kij = parameters((methane, propane), 0.017)
    x = [0.37, 0.63]
    T, P = 350.0, 3.0e6
    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    rho = state.rho_mol_m3
    h = 1.0e-5
    reduced(t, r, c) =
        evaluate_pressure(t, r, c, m, sigma, epsilon, kij).Ares_J_mol / (RG * t)

    zfd = 1.0 + (reduced(T, rho * (1 + h), x) -
                 reduced(T, rho * (1 - h), x)) / (2 * h)
    @test isapprox(zfd, state.Z; atol = 1e-7)

    tda = (reduced(T * (1 + h), rho, x) -
           reduced(T * (1 - h), rho, x)) / (2 * h)
    @test isapprox(RG * T * (state.Z - 1.0 - tda),
                   state.Hres_J_mol; rtol = 1e-7)

    direction = [h, -h]
    dx = (reduced(T, rho, x + direction) -
          reduced(T, rho, x - direction)) / (2 * h)
    @test isapprox(dx, state.lnphi[1] - state.lnphi[2]; atol = 1e-7)
end

@testset "Dilute limit" begin
    m, sigma, epsilon, mass, kij = parameters((methane,))
    p = evaluate_pressure(300.0, 1e-6, [1.0], m, sigma, epsilon, kij)
    @test isapprox(p.Z, 1.0; atol = 1e-8)
    @test abs(p.Ares_J_mol) < 1e-5
end

@testset "Binary phase equilibrium" begin
    m, sigma, epsilon, mass, kij = parameters((nitrogen, methane), 0.03)
    T = 110.0
    for x in ([0.1, 0.9], [0.5, 0.5], [0.9, 0.1])
        b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
        @test b.converged
        @test b.P_Pa > 0.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test isapprox(sum(b.y_vapor), 1.0; atol = 1e-14)
        @test b.y_vapor[1] > x[1]

        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon,
                           mass, kij, "vapor")
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol = 1e-8)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol = 1e-8)
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                            log.(b.y_vapor) .- v.lnphi)) < 1e-7
    end
end

@testset "Input validation" begin
    m, sigma, epsilon, mass, kij = parameters((nitrogen, methane), 0.03)
    x = [0.2, 0.8]
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(100.0, -1.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(100.0, 1.0, [0.2, 0.7],
                                                 m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(100.0, 1.0, [-0.1, 1.1],
                                                 m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(100.0, 1.0, x, m, sigma,
                                                 epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(100.0, 0.0, x, m, sigma,
                                             epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(100.0, 1.0e5, x, m, sigma,
                                             epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_state(100.0, 1.0e5, x, m, sigma,
                                             epsilon, [28.0], kij, "vapor")
end