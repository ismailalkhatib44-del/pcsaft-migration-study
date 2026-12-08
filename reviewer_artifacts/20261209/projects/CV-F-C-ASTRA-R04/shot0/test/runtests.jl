using Test
using PCSAFT

const PARAMETERS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
)

function inputs(ids, interaction=0.0)
    ps = [PARAMETERS[i] for i in ids]
    m = [p.m for p in ps]
    sigma = [p.sigma for p in ps]
    epsilon = [p.epsilon for p in ps]
    mass = [p.mass for p in ps]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return m, sigma, epsilon, mass, k
end

# Frozen reference values are confined to validation, never used by the EOS.
# Columns: component indices, T/K, P/Pa, x1, kij, density, Z, Ares, Hres, Sres.
const PUBLIC_ROWS = [
    ((1,), 298.15, 1e6, 1.00, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1e7, 1.00, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1e6, 1.00, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1e7, 1.00, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1e6, 1.00, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1e7, 1.00, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1e6, 1.00, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1e7, 1.00, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1,2), 298.15, 2e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1,2), 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1,2), 298.15, 8e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1,2), 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2,3), 423.15, 2e6, 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2,3), 423.15, 8e6, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2,3), 423.15, 8e6, 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2,3), 423.15, 8e6, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3,4), 548.15, 2e6, 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3,4), 548.15, 8e6, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3,4), 548.15, 8e6, 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3,4), 548.15, 8e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public reference, displayed-value precision" begin
    for row in PUBLIC_ROWS
        ids, T, P, x1, interaction, rho, z, a, h, entropy = row
        m, sigma, epsilon, mass, k = inputs(ids, interaction)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=2e-3, atol=0.03)
        @test isapprox(s.Z, z; rtol=2e-3, atol=7e-5)
        @test isapprox(s.Ares_J_mol, a; rtol=3e-3, atol=0.05)
        @test isapprox(s.Hres_J_mol, h; rtol=3e-3, atol=0.2)
        @test isapprox(s.Sres_J_mol_K, entropy; rtol=4e-3, atol=0.002)

        fixed = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=1e-8)
        @test isapprox(sum(x .* s.lnphi) * R * T, s.Gres_J_mol;
                       rtol=1e-10, atol=1e-8)
        @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                       s.Gres_J_mol; rtol=1e-10, atol=1e-8)
    end
end

@testset "Dilute limit and exact vacuum" begin
    m, sigma, epsilon, mass, k = inputs((2, 3))
    x = [0.3, 0.7]
    p0 = evaluate_pressure(350.0, 0.0, x, m, sigma, epsilon, k)
    @test p0.converged
    @test p0.P_Pa == 0.0
    @test p0.Z == 1.0
    @test p0.Ares_J_mol == 0.0
    dilute = evaluate_state(350.0, 0.01, x, m, sigma, epsilon, mass, k, "vapor")
    @test dilute.converged
    @test abs(dilute.Z - 1.0) < 1e-7
    @test maximum(abs.(dilute.lnphi)) < 1e-7
end

@testset "Independent thermodynamic finite differences" begin
    T = 380.0
    rho = 1800.0
    x = [0.35, 0.65]
    m, sigma, epsilon, mass, k = inputs((2, 3), 0.018)
    fixed = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    @test fixed.P_Pa > 0.0
    h = rho * 1e-5
    aplus = evaluate_pressure(T, rho + h, x, m, sigma, epsilon, k).Ares_J_mol
    aminus = evaluate_pressure(T, rho - h, x, m, sigma, epsilon, k).Ares_J_mol
    zfd = 1.0 + rho * (aplus - aminus) / (2h * R * T)
    @test isapprox(fixed.Z, zfd; rtol=1e-7, atol=1e-8)

    s = evaluate_state(T, fixed.P_Pa, x, m, sigma, epsilon, mass, k, "vapor")
    @test s.converged
    @test isapprox(s.rho_mol_m3, rho; rtol=1e-8)
    dT = T * 1e-5
    atplus = evaluate_pressure(T + dT, rho, x, m, sigma, epsilon, k).Ares_J_mol
    atminus = evaluate_pressure(T - dT, rho, x, m, sigma, epsilon, k).Ares_J_mol
    entropy_fd = -(atplus - atminus) / (2dT)
    @test isapprox(s.Sres_J_mol_K, entropy_fd; rtol=1e-7, atol=1e-6)

    # Differentiate total residual Helmholtz energy at constant T and volume.
    volume = 1.0 / rho
    amounts = copy(x)
    function total_ares(nn)
        total = sum(nn)
        composition = nn ./ total
        density = total / volume
        a = evaluate_pressure(T, density, composition, m, sigma, epsilon, k)
        return total * a.Ares_J_mol
    end
    for i in 1:2
        dh = 1e-5
        np = copy(amounts)
        nm = copy(amounts)
        np[i] += dh
        nm[i] -= dh
        mu_fd = (total_ares(np) - total_ares(nm)) / (2dh * R * T)
        @test isapprox(s.lnphi[i] + log(s.Z), mu_fd; rtol=1e-7, atol=1e-7)
    end
end

@testset "Component permutation and absent component" begin
    m, sigma, epsilon, mass, k = inputs((1, 2), 0.03)
    x = [0.2, 0.8]
    s = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mass, k, "stable")
    r = [2, 1]
    t = evaluate_state(298.15, 8e6, x[r], m[r], sigma[r], epsilon[r],
                       mass[r], k[r, r], "stable")
    @test isapprox(s.rho_mol_m3, t.rho_mol_m3; rtol=1e-11)
    @test isapprox(s.lnphi, t.lnphi[r]; rtol=1e-10, atol=1e-11)
    mix = evaluate_state(298.15, 1e6, [0.0, 1.0], m, sigma, epsilon, mass, k, "stable")
    mp, sp, ep, wp, kp = inputs((2,))
    pure = evaluate_state(298.15, 1e6, [1.0], mp, sp, ep, wp, kp, "stable")
    @test isapprox(mix.rho_mol_m3, pure.rho_mol_m3; rtol=1e-10)
    @test isapprox(mix.lnphi[2], pure.lnphi[1]; rtol=1e-10)
end

@testset "Binary bubble fugacity and pressure closure" begin
    m, sigma, epsilon, mass, k = inputs((3, 4))
    T = 300.0
    x = [0.5, 0.5]
    b = bubble_point(T, x, m, sigma, epsilon, mass, k)
    @test b.converged
    if b.converged
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, k, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(b.y_vapor) .- v.lnphi)) < 2e-6
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=3e-5)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=3e-5)
    end

    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        l = evaluate_state(T, endpoint.P_Pa, [1.0, 0.0],
                           m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(T, endpoint.P_Pa, [1.0, 0.0],
                           m, sigma, epsilon, mass, k, "vapor")
        @test abs(l.lnphi[1] - v.lnphi[1]) < 2e-6
    end
end

@testset "Input rejection" begin
    m, sigma, epsilon, mass, k = inputs((2,))
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0],
                                               m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0],
                                               m, sigma, epsilon, mass, k, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0],
                                                 m, sigma, epsilon, ones(1, 1))
end