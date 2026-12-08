using Test
using PCSAFT

# Parameters and rounded reference values supplied in the frozen packet.
# Columns of each reference tuple are rho, Z, Ares, Hres, and Sres(T,rho).
const FLUIDS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
]

const PUBLIC_CASES = [
    (298.15, 1.0e6, [1], [1.0], 0.0, (404.64, 0.9969, -7.9182, -68.22, -0.1768)),
    (298.15, 1.0e7, [1], [1.0], 0.0, (4062.73, 0.9929, -50.5755, -608.18, -1.8113)),
    (298.15, 1.0e6, [2], [1.0], 0.0, (411.07, 0.9813, -46.8815, -163.74, -0.2367)),
    (298.15, 1.0e7, [2], [1.0], 0.0, (4815.90, 0.8376, -478.8895, -1693.05, -2.7223)),
    (423.15, 1.0e6, [3], [1.0], 0.0, (301.06, 0.9441, -199.8159, -615.21, -0.5170)),
    (423.15, 1.0e7, [3], [1.0], 0.0, (5864.61, 0.4847, -2836.5004, -8681.56, -9.5284)),
    (548.15, 1.0e6, [4], [1.0], 0.0, (243.31, 0.9018, -462.6493, -1444.48, -0.9745)),
    (548.15, 1.0e7, [4], [1.0], 0.0, (4475.52, 0.4903, -5208.2323, -17111.90, -17.4778)),
    (298.15, 2.0e6, [1,2], [0.5,0.5], 0.03, (822.09, 0.9814, -47.8709, -216.35, -0.4103)),
    (298.15, 8.0e6, [1,2], [0.25,0.75], 0.03, (3561.67, 0.9061, -269.2326, -1067.81, -1.8976)),
    (298.15, 8.0e6, [1,2], [0.5,0.5], 0.03, (3431.49, 0.9405, -177.2957, -837.18, -1.7182)),
    (298.15, 8.0e6, [1,2], [0.75,0.25], 0.03, (3333.73, 0.9680, -103.8937, -651.16, -1.5698)),
    (423.15, 2.0e6, [2,3], [0.5,0.5], 0.0, (596.37, 0.9532, -169.1060, -580.44, -0.5830)),
    (423.15, 8.0e6, [2,3], [0.25,0.75], 0.0, (3259.66, 0.6976, -1287.0971, -4100.81, -4.1349)),
    (423.15, 8.0e6, [2,3], [0.5,0.5], 0.0, (2751.76, 0.8263, -706.2933, -2441.60, -2.6569)),
    (423.15, 8.0e6, [2,3], [0.75,0.25], 0.0, (2483.84, 0.9155, -339.8320, -1374.14, -1.7414)),
    (548.15, 2.0e6, [3,4], [0.5,0.5], 0.0, (491.64, 0.8926, -512.7661, -1676.75, -1.2304)),
    (548.15, 8.0e6, [3,4], [0.25,0.75], 0.0, (3525.82, 0.4978, -3623.4371, -11748.81, -10.6481)),
    (548.15, 8.0e6, [3,4], [0.5,0.5], 0.0, (2820.63, 0.6223, -2363.0848, -7785.79, -6.7525)),
    (548.15, 8.0e6, [3,4], [0.75,0.25], 0.0, (2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)),
]

function parameters(ids, interaction=0.0)
    fluids = FLUIDS[ids]
    m = [f.m for f in fluids]
    sigma = [f.sigma for f in fluids]
    epsilon = [f.epsilon for f in fluids]
    mass = [f.mass for f in fluids]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2
        k[1,2] = interaction
        k[2,1] = interaction
    end
    m, sigma, epsilon, mass, k
end

@testset "Rounded public references" begin
    for (index, case) in enumerate(PUBLIC_CASES)
        T, P, ids, x, interaction, expected = case
        m, sigma, epsilon, mass, k = parameters(ids, interaction)
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @testset "Public row $index" begin
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, expected[1]; rtol=3e-3, atol=0.03)
                @test isapprox(s.Z, expected[2]; rtol=3e-3, atol=6e-5)
                @test isapprox(s.Ares_J_mol, expected[3]; rtol=3e-3, atol=0.1)
                @test isapprox(s.Hres_J_mol, expected[4]; rtol=3e-3, atol=0.5)
                @test isapprox(s.Sres_J_mol_K, expected[5]; rtol=3e-3, atol=0.01)
                fixed = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
                @test fixed.converged
                @test isapprox(fixed.P_Pa, P; rtol=2e-9, atol=1e-5)
                @test isapprox(s.Gres_J_mol, R*T*sum(x .* s.lnphi); rtol=2e-11, atol=1e-8)
                @test isapprox(s.Hres_J_mol - T*s.Sres_TP_J_mol_K,
                               s.Gres_J_mol; rtol=2e-12, atol=1e-8)
            end
        end
    end
end

@testset "Independent thermodynamic differences and invariance" begin
    m, sigma, epsilon, mass, k = parameters([1,2], 0.03)
    T, P, x = 298.15, 8e6, [0.3,0.7]
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    @test s.converged
    rho = s.rho_mol_m3
    h = rho * 1e-5
    plus = evaluate_pressure(T, rho+h, x, m, sigma, epsilon, k)
    minus = evaluate_pressure(T, rho-h, x, m, sigma, epsilon, k)
    z_from_energy = 1 + rho*(plus.Ares_J_mol-minus.Ares_J_mol)/(2*h*R*T)
    @test isapprox(z_from_energy, s.Z; rtol=2e-7, atol=2e-8)

    hT = 0.002
    tp = evaluate_pressure(T+hT, rho, x, m, sigma, epsilon, k)
    tm = evaluate_pressure(T-hT, rho, x, m, sigma, epsilon, k)
    entropy_difference = -(tp.Ares_J_mol-tm.Ares_J_mol)/(2*hT)
    @test isapprox(entropy_difference, s.Sres_J_mol_K; rtol=2e-7, atol=1e-7)
    @test isapprox(s.Hres_J_mol,
                   s.Ares_J_mol + T*s.Sres_J_mol_K + (s.Z-1)*R*T;
                   rtol=2e-12, atol=1e-9)

    order = [2,1]
    swapped = evaluate_state(T, P, x[order], m[order], sigma[order],
                             epsilon[order], mass[order], k[order,order], "stable")
    @test swapped.converged
    @test isapprox(swapped.rho_mol_m3, rho; rtol=1e-11)
    @test isapprox(swapped.lnphi, s.lnphi[order]; rtol=1e-10, atol=1e-11)

    zero_density = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test zero_density.converged
    @test zero_density.P_Pa == 0
    @test zero_density.Z == 1
    @test zero_density.Ares_J_mol == 0

    dilute = evaluate_state(T, 1.0, x, m, sigma, epsilon, mass, k, "vapor")
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-7)
    @test maximum(abs.(dilute.lnphi)) < 1e-7

    endpoint = evaluate_state(T, P, [0.0,1.0], m, sigma, epsilon, mass, k, "stable")
    pure = evaluate_state(T, P, [1.0], m[2:2], sigma[2:2], epsilon[2:2],
                          mass[2:2], zeros(1,1), "stable")
    @test endpoint.converged && pure.converged
    @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1e-11)
    @test isapprox(endpoint.lnphi[2], pure.lnphi[1]; atol=1e-10)
    @test isfinite(endpoint.lnphi[1])
end

@testset "Vapor-liquid equilibrium" begin
    m, sigma, epsilon, mass, k = parameters([3,4])
    T, x = 330.0, [0.4,0.6]
    b = bubble_point(T, x, m, sigma, epsilon, mass, k)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0
        @test isapprox(sum(b.y_vapor), 1.0; atol=2e-15)
        @test all(z -> z > 0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        liquid = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        vapor = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, k, "vapor")
        @test liquid.converged && vapor.converged
        @test maximum(abs.(log.(x) .+ liquid.lnphi .-
                           log.(b.y_vapor) .- vapor.lnphi)) < 2e-7
        @test isapprox(liquid.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-9)
        @test isapprox(vapor.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-9)
    end

    m, sigma, epsilon, mass, k = parameters([2])
    pure_bubble = bubble_point(150.0, [1.0], m, sigma, epsilon, mass, k)
    @test pure_bubble.converged
    if pure_bubble.converged
        liquid = evaluate_state(150.0, pure_bubble.P_Pa, [1.0],
                                m, sigma, epsilon, mass, k, "liquid")
        vapor = evaluate_state(150.0, pure_bubble.P_Pa, [1.0],
                               m, sigma, epsilon, mass, k, "vapor")
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
        @test isapprox(liquid.lnphi[1], vapor.lnphi[1]; atol=2e-8)
    end
end

@testset "Input validation" begin
    m, sigma, epsilon, mass, k = parameters([1,2])
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, [0.5,0.5], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [0.5,0.5], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.6,0.6], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [-0.1,1.1], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5,0.5], m, sigma, epsilon, zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5,0.5], m, sigma, epsilon, [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [0.5,0.5], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.5,0.5], m, sigma, epsilon, mass, k, "unknown")
end