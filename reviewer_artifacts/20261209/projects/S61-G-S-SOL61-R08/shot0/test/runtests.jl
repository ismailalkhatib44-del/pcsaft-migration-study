using Test
using GrossPCSAFT

# Public fixture data is confined to validation, not the implementation.
const PARAMETERS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

# component indices, T/K, P/Pa, x1, rho, Z, Ares, Hres, Sres(T,V)
const PUBLIC_ROWS = (
    (1, 0, 298.15, 1e6, 1.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1e7, 1.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1e6, 1.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1e7, 1.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1e6, 1.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1e7, 1.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1e6, 1.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1e7, 1.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2e6, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2e6, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
)

@testset "Frozen public states" begin
    for row in PUBLIC_ROWS
        i, j, T, P, x1, rho, Z, A, H, S = row
        indices = j == 0 ? [i] : [i, j]
        m = [PARAMETERS[k].m for k in indices]
        sigma = [PARAMETERS[k].sigma for k in indices]
        epsilon = [PARAMETERS[k].epsilon for k in indices]
        masses = [PARAMETERS[k].mass for k in indices]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(length(indices), length(indices))
        if i == 1 && j == 2
            kij[1, 2] = kij[2, 1] = 0.030
        end
        result = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
        @test result.converged
        @test isapprox(result.rho_mol_m3, rho; rtol=3e-3, atol=0.1)
        @test isapprox(result.Z, Z; rtol=3e-3, atol=1e-4)
        @test isapprox(result.Ares_J_mol, A; rtol=3e-3, atol=0.2)
        @test isapprox(result.Hres_J_mol, H; rtol=3e-3, atol=0.5)
        @test isapprox(result.Sres_J_mol_K, S; rtol=3e-3, atol=0.01)
        rebuilt = evaluate_pressure(T, result.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test rebuilt.converged
        @test isapprox(rebuilt.P_Pa, P; rtol=1e-8)
        @test isapprox(rebuilt.Z, result.Z; rtol=1e-11, atol=1e-12)
    end
end

@testset "Thermodynamic identities and permutation" begin
    T = 423.15
    P = 8e6
    x = [0.35, 0.65]
    m = [1.0, 2.002]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    masses = [16.0425, 44.0956]
    kij = [0.0 0.017; 0.017 0.0]
    s = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
    rho = s.rho_mol_m3
    dr = rho * 1e-4
    ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, kij).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(1.0 + rho * (ap - am) / (2dr * R * T), s.Z; rtol=1e-6)

    dt = 0.002
    atp = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    atm = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(-(atp - atm) / (2dt), s.Sres_TV_J_mol_K; rtol=1e-6)
    @test isapprox(s.Sres_PT_J_mol_K,
                   s.Sres_J_mol_K + R * log(s.Z); rtol=1e-12)
    @test isapprox(s.Gres_PT_J_mol,
                   s.Hres_J_mol - T * s.Sres_PT_J_mol_K; rtol=1e-12)
    @test isapprox(sum(x .* s.lnphi) * R * T, s.Gres_PT_J_mol; rtol=1e-11)

    perm = [2, 1]
    r = evaluate_state(T, P, x[perm], m[perm], sigma[perm],
                       epsilon[perm], masses[perm], kij[perm, perm], "stable")
    @test isapprox(r.rho_mol_m3, s.rho_mol_m3; rtol=1e-10)
    @test isapprox(r.Hres_J_mol, s.Hres_J_mol; rtol=1e-10)
    @test all(isapprox.(r.lnphi, s.lnphi[perm]; rtol=1e-9, atol=1e-11))
end

@testset "Limits and validation" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    kij = zeros(1, 1)
    p0 = evaluate_pressure(1000.0, 0.0, [1.0], m, sigma, epsilon, kij)
    @test p0.converged
    @test p0.P_Pa == 0.0
    @test p0.Z == 1.0
    @test p0.Ares_J_mol == 0.0
    pd = evaluate_pressure(1000.0, 1e-5, [1.0], m, sigma, epsilon, kij)
    @test isapprox(pd.P_Pa, 1e-5 * R * 1000.0; rtol=1e-7)
    @test_throws ArgumentError evaluate_pressure(-1.0, 100.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.8], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, sigma, epsilon, [16.0], kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, sigma, epsilon, [16.0], kij, "unknown")
    @test_throws DomainError evaluate_pressure(300.0, 1e9, [1.0], m, sigma, epsilon, kij)
end

@testset "Binary bubble fugacity equality" begin
    T = 300.0
    x = [0.5, 0.5]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    masses = [44.0956, 86.1754]
    kij = zeros(2, 2)
    b = bubble_point(T, x, m, sigma, epsilon, masses, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-12)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        L = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, masses, kij, "liquid")
        V = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, masses, kij, "vapor")
        residual = log.(x) .+ L.lnphi .- log.(b.y_vapor) .- V.lnphi
        @test maximum(abs.(residual)) < 2e-7
    end
end