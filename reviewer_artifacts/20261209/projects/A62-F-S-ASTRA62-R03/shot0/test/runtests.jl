using Test
using ChainSAFT

const RGAS = 8.31446261815324

const nitrogen = (1.2414, 3.2992, 89.223, 28.0134)
const methane = (1.0000, 3.7039, 150.030, 16.0425)
const propane = (2.0020, 3.6184, 208.110, 44.0956)
const hexane = (3.0576, 3.7983, 236.770, 86.1754)

function parameters(components, k)
    n = length(components)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = kij[2, 1] = k
    end
    return ([c[1] for c in components],
            [c[2] for c in components],
            [c[3] for c in components],
            [c[4] for c in components], kij)
end

@testset "Public homogeneous states" begin
    # Expected values are rounded public EgiChem results from the packet.
    # They are confined to the test suite.
    cases = (
        ((nitrogen,), 298.15, 1.0e6, [1.0], 0.0,
            404.64, 0.9969, -7.9182, -68.22, -0.1768),
        ((nitrogen,), 298.15, 1.0e7, [1.0], 0.0,
            4062.73, 0.9929, -50.5755, -608.18, -1.8113),
        ((methane,), 298.15, 1.0e7, [1.0], 0.0,
            4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
        ((propane,), 423.15, 1.0e7, [1.0], 0.0,
            5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
        ((hexane,), 548.15, 1.0e7, [1.0], 0.0,
            4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
        ((nitrogen, methane), 298.15, 8.0e6, [0.25, 0.75], 0.03,
            3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
        ((methane, propane), 423.15, 8.0e6, [0.5, 0.5], 0.0,
            2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
        ((propane, hexane), 548.15, 8.0e6, [0.25, 0.75], 0.0,
            3525.82, 0.4978, -3623.4371, -11748.81, -10.6481)
    )

    for row in cases
        components, T, P, x, k, rho, z, a, h, s = row
        m, sigma, epsilon, mass, kij = parameters(components, k)
        state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=5e-4, atol=0.015)
        @test isapprox(state.Z, z; rtol=5e-4, atol=0.0001)
        @test isapprox(state.Ares_J_mol, a; rtol=1e-3, atol=0.01)
        @test isapprox(state.Hres_J_mol, h; rtol=1e-3, atol=0.03)
        @test isapprox(state.Sres_J_mol_K, s; rtol=1e-3, atol=0.0003)

        p = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test isapprox(p.P_Pa, P; rtol=1e-10)
        @test isapprox(p.Z, state.Z; rtol=1e-10)
        @test isapprox(p.Ares_J_mol, state.Ares_J_mol; rtol=1e-12)
        @test isapprox(sum(x .* state.lnphi),
                       state.Gres_J_mol / (RGAS * T); atol=2e-12)
        @test isapprox(state.Hres_J_mol - T * state.Sres_TP_J_mol_K,
                       state.Gres_J_mol; atol=1e-8)
    end
end

@testset "Independent thermodynamic derivatives" begin
    T = 330.0
    rho = 3500.0
    x = [0.37, 0.63]
    m, sigma, epsilon, mass, kij = parameters((methane, propane), 0.018)
    pressure(t, r, y) = evaluate_pressure(t, r, y, m, sigma, epsilon, kij)
    energy(t, r, y) = pressure(t, r, y).Ares_J_mol / (RGAS * t)
    p = pressure(T, rho, x)
    dr = rho * 1.0e-5
    da = (energy(T, rho + dr, x) - energy(T, rho - dr, x)) / (2 * dr)
    @test isapprox(p.Z - 1, rho * da; rtol=2e-7, atol=1e-9)

    state = evaluate_state(T, p.P_Pa, x, m, sigma, epsilon, mass, kij, "vapor")
    r = state.rho_mol_m3
    dt = 0.002
    at = (energy(T + dt, r, x) - energy(T - dt, r, x)) / (2 * dt)
    @test isapprox(state.Hres_J_mol / (RGAS * T),
                   -T * at + state.Z - 1; atol=1e-8)

    dx = 1.0e-5
    xp = x + [dx, -dx]
    xm = x - [dx, -dx]
    ax = (energy(T, r, xp) - energy(T, r, xm)) / (2 * dx)
    @test isapprox(state.lnphi[1] - state.lnphi[2], ax; atol=1e-8)

    reversed = evaluate_state(T, p.P_Pa, reverse(x), reverse(m),
        reverse(sigma), reverse(epsilon), reverse(mass), kij, "vapor")
    @test isapprox(reversed.rho_mol_m3, state.rho_mol_m3; rtol=1e-10)
    @test isapprox(reverse(reversed.lnphi), state.lnphi; atol=1e-10)
end

@testset "Phase roots and dilute limit" begin
    m, sigma, epsilon, mass, kij = parameters((methane,), 0.0)
    x = [1.0]
    v = evaluate_state(150.0, 1.0e6, x, m, sigma, epsilon, mass, kij, "vapor")
    l = evaluate_state(150.0, 1.0e6, x, m, sigma, epsilon, mass, kij, "liquid")
    s = evaluate_state(150.0, 1.0e6, x, m, sigma, epsilon, mass, kij, "stable")
    @test l.rho_mol_m3 > v.rho_mol_m3
    @test isapprox(s.Gres_J_mol, min(l.Gres_J_mol, v.Gres_J_mol); atol=1e-8)
    zero_state = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test zero_state.Z == 1.0
    @test zero_state.P_Pa == 0.0
    @test zero_state.Ares_J_mol == 0.0
end

@testset "Bubble fugacity and pressure closure" begin
    T = 300.0
    x = [0.5, 0.5]
    m, sigma, epsilon, mass, kij = parameters((propane, hexane), 0.0)
    bp = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test bp.converged
    if bp.converged
        @test bp.P_Pa > 0.0
        @test bp.rho_liquid_mol_m3 > bp.rho_vapor_mol_m3 > 0.0
        @test isapprox(sum(bp.y_vapor), 1.0; atol=1e-13)
        @test bp.y_vapor[1] > x[1]
        l = evaluate_state(T, bp.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(T, bp.P_Pa, bp.y_vapor, m, sigma, epsilon,
                           mass, kij, "vapor")
        @test isapprox(l.rho_mol_m3, bp.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(v.rho_mol_m3, bp.rho_vapor_mol_m3; rtol=1e-8)
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(bp.y_vapor) .- v.lnphi)) < 1e-7
    end
end

@testset "Input rejection" begin
    m, sigma, epsilon, mass, kij = parameters((nitrogen, methane), 0.03)
    x = [0.5, 0.5]
    @test_throws ArgumentError evaluate_state(0.0, 1e5, x, m, sigma,
                                               epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, x, m, sigma,
                                               epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.3, 0.3],
                                                 m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.1, 1.1],
                                                 m, sigma, epsilon, kij)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, x,
                                                     [1.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, sigma,
                                                 epsilon, [0.0 0.01; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, sigma,
                                               epsilon, mass, kij, "unknown")
end