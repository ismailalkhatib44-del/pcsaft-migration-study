using Test
using PCSAFTTitan

const PARAMETERS = (
    (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (mass=16.0425, m=1.0, sigma=3.7039, epsilon=150.03),
    (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.11),
    (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.77)
)

# Public validation data only. These values are not loaded by the EOS module.
# Columns: T, P, component indices, x1, kij, rho, Z, Ares, Hres, Sres(T,rho).
const PUBLIC_ROWS = [
    (298.15, 1e6, 1, 0, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, 1, 0, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, 2, 0, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, 2, 0, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, 3, 0, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, 3, 0, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, 4, 0, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, 4, 0, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, 1, 2, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, 1, 2, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, 1, 2, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, 1, 2, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, 2, 3, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, 2, 3, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, 2, 3, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, 2, 3, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, 3, 4, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, 3, 4, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, 3, 4, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, 3, 4, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

function row_inputs(row)
    indices = row[4] == 0 ? [row[3]] : [row[3], row[4]]
    params = [PARAMETERS[i] for i in indices]
    x = length(indices) == 1 ? [1.0] : [row[5], 1 - row[5]]
    k = zeros(length(indices), length(indices))
    if length(indices) == 2
        k[1, 2] = k[2, 1] = row[6]
    end
    return (x=x, m=[p.m for p in params], sigma=[p.sigma for p in params],
            epsilon=[p.epsilon for p in params], mass=[p.mass for p in params], kij=k)
end

@testset "Public reference states" begin
    for (index, row) in enumerate(PUBLIC_ROWS)
        @testset "Public row $index" begin
            p = row_inputs(row)
            s = evaluate_state(row[1], row[2], p.x, p.m, p.sigma,
                               p.epsilon, p.mass, p.kij, "stable")
            @test s.converged
            @test isapprox(s.rho_mol_m3, row[7]; atol=0.08, rtol=3e-5)
            @test isapprox(s.Z, row[8]; atol=6e-5, rtol=0)
            @test isapprox(s.Ares_J_mol, row[9]; atol=0.25, rtol=3e-5)
            @test isapprox(s.Hres_J_mol, row[10]; atol=0.75, rtol=5e-5)
            @test isapprox(s.Sres_J_mol_K, row[11]; atol=0.006, rtol=5e-5)
            fixed = evaluate_pressure(row[1], s.rho_mol_m3, p.x, p.m,
                                      p.sigma, p.epsilon, p.kij)
            @test isapprox(fixed.P_Pa, row[2]; rtol=3e-8)
            @test isapprox(s.Gres_J_mol,
                           s.Hres_J_mol - row[1] * s.Sres_PT_J_mol_K;
                           atol=1e-8, rtol=1e-10)
        end
    end
end

@testset "Independent thermodynamic finite differences" begin
    p = row_inputs(PUBLIC_ROWS[15])
    T, rho = 423.15, 2500.0
    q = evaluate_pressure(T, rho, p.x, p.m, p.sigma, p.epsilon, p.kij)
    drho = rho * 1e-5
    qp = evaluate_pressure(T, rho + drho, p.x, p.m, p.sigma, p.epsilon, p.kij)
    qm = evaluate_pressure(T, rho - drho, p.x, p.m, p.sigma, p.epsilon, p.kij)
    Z_derivative = 1 + rho * (qp.Ares_J_mol - qm.Ares_J_mol) / (2 * drho * R * T)
    @test isapprox(q.Z, Z_derivative; atol=2e-7, rtol=2e-7)

    s = evaluate_state(T, q.P_Pa, p.x, p.m, p.sigma, p.epsilon, p.mass, p.kij, "stable")
    dT = T * 1e-5
    ap = evaluate_pressure(T + dT, s.rho_mol_m3, p.x, p.m,
                           p.sigma, p.epsilon, p.kij).Ares_J_mol / (R * (T + dT))
    am = evaluate_pressure(T - dT, s.rho_mol_m3, p.x, p.m,
                           p.sigma, p.epsilon, p.kij).Ares_J_mol / (R * (T - dT))
    H_derivative = R * T * (-T * (ap - am) / (2 * dT) + s.Z - 1)
    @test isapprox(s.Hres_J_mol, H_derivative; atol=0.002, rtol=2e-6)
end

@testset "Limits and invalid inputs" begin
    m, sigma, epsilon, mass = [1.0], [3.7039], [150.03], [16.0425]
    k = zeros(1, 1)
    q = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, k)
    @test q.P_Pa == 0
    @test q.Z == 1
    @test q.Ares_J_mol == 0
    dilute = evaluate_state(300.0, 1.0, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test isapprox(dilute.Z, 1.0; atol=1e-6)
    @test abs(dilute.lnphi[1]) < 1e-6
    @test_throws ArgumentError evaluate_pressure(0.0, 10.0, [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.9], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, sigma, epsilon, mass, k, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5, 0.5],
        [1.0, 1.2], [3.7, 3.3], [150.0, 90.0], [0.0 0.03; 0.04 0.0])
end

@testset "Titan phase branches and bubble fugacities" begin
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    k = [0.0 0.03; 0.03 0.0]
    T = 110.0
    liquid = evaluate_state(T, 1e5, x, m, sigma, epsilon, mass, k, "liquid")
    vapor = evaluate_state(T, 1e5, x, m, sigma, epsilon, mass, k, "vapor")
    @test liquid.rho_mol_m3 > 20 * vapor.rho_mol_m3
    @test all(isfinite, liquid.lnphi)
    @test all(isfinite, vapor.lnphi)

    b = bubble_point(T, x, m, sigma, epsilon, mass, k)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 * 1.001
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, k, "vapor")
        residual = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
        @test maximum(abs.(residual)) < 2e-7
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-7)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-7)
    end
end