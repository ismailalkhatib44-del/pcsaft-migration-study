using Test
using TitanPCSAFT

const COMPONENTS = (
    (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770),
)

function inputs(indices, fraction, interaction=0.0)
    components = [COMPONENTS[i] for i in indices]
    n = length(components)
    x = n == 1 ? [1.0] : [fraction, 1.0 - fraction]
    kij = n == 1 ? zeros(1, 1) : [0.0 interaction; interaction 0.0]
    return (x=x, m=[c.m for c in components],
            sigma=[c.sigma for c in components],
            epsilon=[c.epsilon for c in components],
            mass=[c.mass for c in components], kij=kij)
end

state(T, P, v, phase="stable") =
    evaluate_state(T, P, v.x, v.m, v.sigma, v.epsilon, v.mass, v.kij, phase)

pressure(T, rho, v) =
    evaluate_pressure(T, rho, v.x, v.m, v.sigma, v.epsilon, v.kij)

# Frozen public reference values are used only by these tests.
# Each row contains T(K), P(Pa), component indices, x1, kij,
# followed by rho, Z, Ares, Hres, Sres.
const PUBLIC_ROWS = (
    (298.15, 1.0e6, (1,), 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1.0e7, (1,), 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1.0e6, (2,), 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1.0e7, (2,), 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1.0e6, (3,), 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1.0e7, (3,), 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1.0e6, (4,), 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1.0e7, (4,), 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2.0e6, (1, 2), 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8.0e6, (1, 2), 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8.0e6, (1, 2), 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8.0e6, (1, 2), 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2.0e6, (2, 3), 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8.0e6, (2, 3), 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8.0e6, (2, 3), 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8.0e6, (2, 3), 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2.0e6, (3, 4), 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8.0e6, (3, 4), 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8.0e6, (3, 4), 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8.0e6, (3, 4), 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
)

@testset "Frozen public references and thermodynamic identities" begin
    for row in PUBLIC_ROWS
        T, P, indices, fraction, interaction, rho, Z, A, H, S = row
        v = inputs(indices, fraction, interaction)
        s = state(T, P, v)
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, rho; rtol=0.003, atol=0.02)
            @test isapprox(s.Z, Z; rtol=0.003, atol=0.0001)
            @test isapprox(s.Ares_J_mol, A; rtol=0.003, atol=0.1)
            @test isapprox(s.Hres_J_mol, H; rtol=0.003, atol=0.3)
            @test isapprox(s.Sres_J_mol_K, S; rtol=0.003, atol=0.005)
            f = pressure(T, s.rho_mol_m3, v)
            @test f.converged
            @test isapprox(f.P_Pa, P; rtol=1.0e-8, atol=5.0e-5)
            @test isapprox(s.Z, P / (s.rho_mol_m3 * R * T); rtol=1.0e-13)
            @test isapprox(T * s.Sres_J_mol_K,
                           s.Hres_J_mol - R * T * (s.Z - 1.0) - s.Ares_J_mol;
                           rtol=1.0e-12, atol=1.0e-10)
            @test isapprox(sum(v.x .* s.mu_res_RT),
                           s.Ares_J_mol / (R * T) + s.Z - 1.0;
                           rtol=1.0e-11, atol=1.0e-12)
        end
    end
end

@testset "Limits, permutation, and validation" begin
    v = inputs((1, 2), 0.3, 0.03)
    vacuum = pressure(300.0, 0.0, v)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0
    dilute = pressure(300.0, 1.0e-8, v)
    @test isapprox(dilute.Z, 1.0; atol=1.0e-10)

    s = state(298.15, 8.0e6, v)
    reverse_state = evaluate_state(298.15, 8.0e6, reverse(v.x), reverse(v.m),
                                   reverse(v.sigma), reverse(v.epsilon),
                                   reverse(v.mass), v.kij, "stable")
    @test s.converged && reverse_state.converged
    if s.converged && reverse_state.converged
        @test isapprox(s.rho_mol_m3, reverse_state.rho_mol_m3; rtol=1.0e-10)
        @test isapprox(s.lnphi, reverse(reverse_state.lnphi); rtol=1.0e-9, atol=1.0e-11)
    end

    @test_throws ArgumentError state(0.0, 1.0e5, v)
    @test_throws ArgumentError state(300.0, -1.0, v)
    @test_throws ArgumentError state(300.0, 1.0e5, v, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0,
        [0.2, 0.2], v.m, v.sigma, v.epsilon, v.kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0,
        v.x, v.m, v.sigma, v.epsilon, [0.0 0.03; 0.04 0.0])
end

@testset "Titan binary bubble and phase consistency" begin
    v = inputs((1, 2), 0.2, 0.03)
    b = bubble_point(110.0, v.x, v.m, v.sigma, v.epsilon, v.mass, v.kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = state(110.0, b.P_Pa, v, "liquid")
        vapor = evaluate_state(110.0, b.P_Pa, b.y_vapor, v.m, v.sigma,
                               v.epsilon, v.mass, v.kij, "vapor")
        @test l.converged && vapor.converged
        if l.converged && vapor.converged
            @test maximum(abs.(log.(v.x) .+ l.lnphi .-
                               log.(b.y_vapor) .- vapor.lnphi)) < 1.0e-7
        end
    end
end