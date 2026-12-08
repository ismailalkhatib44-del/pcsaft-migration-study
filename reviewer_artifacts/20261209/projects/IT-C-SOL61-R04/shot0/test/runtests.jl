using Test
using TitanPCSAFT

const PARAMETERS = (
    (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
)

function inputs(indices, x, interaction)
    p = [PARAMETERS[i] for i in indices]
    m = [t.m for t in p]
    sigma = [t.sigma for t in p]
    epsilon = [t.epsilon for t in p]
    mass = [t.mass for t in p]
    n = length(indices)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = interaction
        kij[2, 1] = interaction
    end
    return x, m, sigma, epsilon, mass, kij
end

# These are test fixtures only. Production code contains no reference-state
# values, identifiers, parameter databases, or case-matching logic.
const PUBLIC_ROWS = [
    (298.15, 1.0e6, [1], [1.0], 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1.0e7, [1], [1.0], 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1.0e6, [2], [1.0], 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1.0e7, [2], [1.0], 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1.0e6, [3], [1.0], 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1.0e7, [3], [1.0], 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1.0e6, [4], [1.0], 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1.0e7, [4], [1.0], 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2.0e6, [1, 2], [0.5, 0.5], 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8.0e6, [1, 2], [0.25, 0.75], 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8.0e6, [1, 2], [0.5, 0.5], 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8.0e6, [1, 2], [0.75, 0.25], 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2.0e6, [2, 3], [0.5, 0.5], 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8.0e6, [2, 3], [0.25, 0.75], 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8.0e6, [2, 3], [0.5, 0.5], 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8.0e6, [2, 3], [0.75, 0.25], 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2.0e6, [3, 4], [0.5, 0.5], 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8.0e6, [3, 4], [0.25, 0.75], 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8.0e6, [3, 4], [0.5, 0.5], 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8.0e6, [3, 4], [0.75, 0.25], 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Supplied public reference states" begin
    for (T, P, indices, xx, interaction, rho, Z, A, H, S) in PUBLIC_ROWS
        x, m, sigma, epsilon, mass, kij = inputs(indices, xx, interaction)
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, rho; rtol=5.0e-4, atol=0.02)
            @test isapprox(s.Z, Z; rtol=5.0e-4, atol=6.0e-5)
            @test isapprox(s.Ares_J_mol, A; rtol=2.0e-3, atol=0.02)
            @test isapprox(s.Hres_J_mol, H; rtol=2.0e-3, atol=0.05)
            @test isapprox(s.Sres_J_mol_K, S; rtol=2.0e-3, atol=0.001)
            p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
            @test p.converged
            @test isapprox(p.P_Pa, P; rtol=2.0e-7, atol=1.0e-4)
            @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol=1.0e-12)
            @test isapprox(s.Hres_J_mol - R * T * (s.Z - 1.0),
                           s.Ares_J_mol + T * s.Sres_J_mol_K;
                           rtol=1.0e-12, atol=1.0e-9)
            @test isapprox(sum(x .* s.lnphi),
                           s.Ares_J_mol / (R * T) + s.Z - 1.0 - log(s.Z);
                           rtol=1.0e-10, atol=1.0e-12)
        end
    end
end

@testset "Ideal limit and parameterization" begin
    x, m, sigma, epsilon, mass, kij = inputs([2], [1.0], 0.0)
    zero_state = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_pressure(300.0, 1.0e-6, x, m, sigma, epsilon, kij)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
    @test isapprox(dilute.P_Pa, 1.0e-6 * R * 300.0; rtol=1.0e-8)

    # An explicit non-fixture parameter set verifies the general interface.
    s = evaluate_state(370.0, 1.3e6, [0.37, 0.63], [1.15, 2.35],
                       [3.45, 3.82], [120.0, 220.0], [23.0, 51.0],
                       [0.0 0.017; 0.017 0.0], "stable")
    @test s.converged
    if s.converged
        @test isapprox(s.rho_mass_kg_m3,
                       s.rho_mol_m3 * (0.37 * 0.023 + 0.63 * 0.051);
                       rtol=1.0e-12)
    end
end

@testset "Input validation" begin
    x, m, sigma, epsilon, mass, kij = inputs([1, 2], [0.5, 0.5], 0.03)
    @test_throws ArgumentError evaluate_state(0.0, 1.0e5, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, x, m, sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.4, 0.4], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [-0.1, 1.1], m, sigma, epsilon, kij)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 100.0, x, [1.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, m, sigma, epsilon, [0.0 0.03; 0.01 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, m, sigma, epsilon, [0.1 0.03; 0.03 0.0])
    @test_throws DomainError evaluate_pressure(300.0, 1.0e9, x, m, sigma, epsilon, kij)
end

@testset "Binary and endpoint coexistence" begin
    x, m, sigma, epsilon, mass, kij = inputs([1, 2], [0.2, 0.8], 0.03)
    T = 110.0
    b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test all(t -> 0.0 < t < 1.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        L = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        V = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, kij, "vapor")
        @test L.converged && V.converged
        if L.converged && V.converged
            mismatch = log.(x) .+ L.lnphi .- log.(b.y_vapor) .- V.lnphi
            @test maximum(abs.(mismatch)) < 2.0e-7
            @test isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-8)
            @test isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-8)
        end
    end
    endpoint = bubble_point(150.0, [0.0, 1.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        @test maximum(abs.(endpoint.log_fugacity_residual)) < 1.0e-7
    end
end