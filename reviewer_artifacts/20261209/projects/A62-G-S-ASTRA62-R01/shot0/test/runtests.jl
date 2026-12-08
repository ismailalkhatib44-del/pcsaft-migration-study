using Test
using ChainSAFT

const GAS_R = 8.31446261815324

# Explicit parameters from the supplied public fixtures.
const COMPONENTS = (
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0000, 3.7039, 150.030, 16.0425),
    (2.0020, 3.6184, 208.110, 44.0956),
    (3.0576, 3.7983, 236.770, 86.1754)
)

function parameters(indices, k)
    m = [COMPONENTS[i][1] for i in indices]
    sigma = [COMPONENTS[i][2] for i in indices]
    energy = [COMPONENTS[i][3] for i in indices]
    mass = [COMPONENTS[i][4] for i in indices]
    kij = length(indices) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
    return m, sigma, energy, mass, kij
end

# Columns are component indices, T in K, pressure in bar, x1, k12,
# molar density, full Z, Ares, Hres and equal-density Sres.
const PUBLIC_STATES = (
    ((1,), 298.15, 10.0, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 100.0, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 10.0, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 100.0, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 10.0, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 100.0, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 10.0, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 100.0, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1,2), 298.15, 20.0, 0.50, 0.030, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1,2), 298.15, 80.0, 0.25, 0.030, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1,2), 298.15, 80.0, 0.50, 0.030, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1,2), 298.15, 80.0, 0.75, 0.030, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2,3), 423.15, 20.0, 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2,3), 423.15, 80.0, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2,3), 423.15, 80.0, 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2,3), 423.15, 80.0, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3,4), 548.15, 20.0, 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3,4), 548.15, 80.0, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3,4), 548.15, 80.0, 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3,4), 548.15, 80.0, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
)

@testset "Public homogeneous states" begin
    for row in PUBLIC_STATES
        indices, T, bar, x1, k, rho, Z, A, H, S = row
        m, sigma, energy, mass, kij = parameters(indices, k)
        x = length(indices) == 1 ? [1.0] : [x1, 1.0 - x1]
        P = bar * 1.0e5
        state = evaluate_state(T, P, x, m, sigma, energy, mass, kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=3.0e-4, atol=0.02)
        @test isapprox(state.Z, Z; atol=2.0e-4)
        @test isapprox(state.Ares_J_mol, A; rtol=5.0e-4, atol=0.02)
        @test isapprox(state.Hres_J_mol, H; rtol=5.0e-4, atol=0.05)
        @test isapprox(state.Sres_J_mol_K, S; rtol=5.0e-4, atol=0.0003)

        fixed = evaluate_pressure(T, state.rho_mol_m3, x,
                                  m, sigma, energy, kij)
        @test isapprox(fixed.P_Pa, P; rtol=1.0e-10)
        @test isapprox(fixed.Ares_J_mol, state.Ares_J_mol; rtol=1.0e-11)
        @test isapprox(sum(x .* state.lnphi) * GAS_R * T,
                       state.Gres_J_mol; rtol=1.0e-10, atol=1.0e-9)
        @test isapprox(state.Hres_J_mol - T * state.Sres_TP_J_mol_K,
                       state.Gres_J_mol; rtol=1.0e-10, atol=1.0e-9)
    end
end

@testset "Helmholtz derivative identities" begin
    m, sigma, energy, mass, kij = parameters((2, 3), 0.017)
    T = 350.0
    x = [0.37, 0.63]
    s = evaluate_state(T, 3.0e6, x, m, sigma, energy, mass, kij, "stable")
    rho = s.rho_mol_m3
    function reduced(t, r, composition)
        result = evaluate_pressure(t, r, composition, m, sigma, energy, kij)
        return result.Ares_J_mol / (GAS_R * t)
    end
    h = 1.0e-5
    ar = (reduced(T, rho * (1.0 + h), x) -
          reduced(T, rho * (1.0 - h), x)) / (2.0 * h)
    at = (reduced(T * (1.0 + h), rho, x) -
          reduced(T * (1.0 - h), rho, x)) / (2.0 * h)
    ax = (reduced(T, rho, x + [h, -h]) -
          reduced(T, rho, x + [-h, h])) / (2.0 * h)
    @test isapprox(ar, s.Z - 1.0; atol=1.0e-8)
    @test isapprox(s.Hres_J_mol / (GAS_R * T),
                   s.Z - 1.0 - at; atol=1.0e-8)
    @test isapprox(ax, s.lnphi[1] - s.lnphi[2]; atol=1.0e-8)

    reverse_state = evaluate_state(T, 3.0e6, reverse(x), reverse(m),
                                   reverse(sigma), reverse(energy),
                                   reverse(mass), kij, "stable")
    @test isapprox(reverse_state.rho_mol_m3, rho; rtol=1.0e-11)
    @test isapprox(reverse_state.lnphi, reverse(s.lnphi); rtol=1.0e-10)
end

@testset "Dilute and composition limits" begin
    m, sigma, energy, mass, kij = parameters((1, 2), 0.03)
    p = evaluate_pressure(300.0, 1.0e-6, [0.4, 0.6], m, sigma, energy, kij)
    @test isapprox(p.Z, 1.0; atol=1.0e-9)
    @test abs(p.Ares_J_mol) < 1.0e-5
    endpoint = evaluate_state(300.0, 1.0e6, [0.0, 1.0], m, sigma, energy,
                              mass, kij, "stable")
    pure = evaluate_state(300.0, 1.0e6, [1.0], m[2:2], sigma[2:2],
                          energy[2:2], mass[2:2], zeros(1, 1), "stable")
    @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-11)
    @test isapprox(endpoint.lnphi[2], pure.lnphi[1]; atol=1.0e-11)
    @test all(isfinite, endpoint.lnphi)
end

@testset "Bubble equilibrium and phase selection" begin
    m, sigma, energy, mass, kij = parameters((3, 4), 0.0)
    T = 320.0
    x = [0.4, 0.6]
    b = bubble_point(T, x, m, sigma, energy, mass, kij)
    @test b.converged
    @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
    @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
    @test b.y_vapor[1] > x[1]
    l = evaluate_state(T, b.P_Pa, x, m, sigma, energy, mass, kij, "liquid")
    v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, energy, mass, kij, "vapor")
    @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-9)
    @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-9)
    @test maximum(abs.(log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi)) < 1.0e-7

    m, sigma, energy, mass, kij = parameters((2, 3), 0.0)
    sat = bubble_point(150.0, [1.0, 0.0], m, sigma, energy, mass, kij)
    @test sat.y_vapor == [1.0, 0.0]
    @test sat.rho_liquid_mol_m3 > sat.rho_vapor_mol_m3
    pureargs = ([1.0], m[1:1], sigma[1:1], energy[1:1], mass[1:1], zeros(1, 1))
    low = evaluate_state(150.0, 0.99 * sat.P_Pa, pureargs..., "stable")
    high = evaluate_state(150.0, 1.01 * sat.P_Pa, pureargs..., "stable")
    @test high.rho_mol_m3 > 2.0 * low.rho_mol_m3
end

@testset "Input validation" begin
    m, sigma, energy, mass, kij = parameters((1, 2), 0.03)
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, [0.5, 0.5],
                                                 m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [0.5, 0.5],
                                                 m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [0.5, 0.5],
                                              m, sigma, energy, mass, kij, "stable")
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.3, 0.4],
                                                 m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [-0.1, 1.1],
                                                 m, sigma, energy, kij)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 100.0, [0.5, 0.5],
                                                     m, sigma, energy, zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5, 0.5],
                                                 m, sigma, energy, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [0.5, 0.5],
                                              m, sigma, energy, mass, kij, "unknown")
end