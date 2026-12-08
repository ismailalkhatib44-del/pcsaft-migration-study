using Test
using TitanPCSAFT

const FLUIDS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
]

# Packet reference values, used only by tests.
# (component1, component2 or 0, x1, T/K, P/Pa, rho, Ares, Hres, Sres)
const PUBLIC_ROWS = [
    (1, 0, 1.00, 298.15, 1.0e6, 404.64, -7.9182, -68.22, -0.1768),
    (1, 0, 1.00, 298.15, 1.0e7, 4062.73, -50.5755, -608.18, -1.8113),
    (2, 0, 1.00, 298.15, 1.0e6, 411.07, -46.8815, -163.74, -0.2367),
    (2, 0, 1.00, 298.15, 1.0e7, 4815.90, -478.8895, -1693.05, -2.7223),
    (3, 0, 1.00, 423.15, 1.0e6, 301.06, -199.8159, -615.21, -0.5170),
    (3, 0, 1.00, 423.15, 1.0e7, 5864.61, -2836.5004, -8681.56, -9.5284),
    (4, 0, 1.00, 548.15, 1.0e6, 243.31, -462.6493, -1444.48, -0.9745),
    (4, 0, 1.00, 548.15, 1.0e7, 4475.52, -5208.2323, -17111.90, -17.4778),
    (1, 2, 0.50, 298.15, 2.0e6, 822.09, -47.8709, -216.35, -0.4103),
    (1, 2, 0.25, 298.15, 8.0e6, 3561.67, -269.2326, -1067.81, -1.8976),
    (1, 2, 0.50, 298.15, 8.0e6, 3431.49, -177.2957, -837.18, -1.7182),
    (1, 2, 0.75, 298.15, 8.0e6, 3333.73, -103.8937, -651.16, -1.5698),
    (2, 3, 0.50, 423.15, 2.0e6, 596.37, -169.1060, -580.44, -0.5830),
    (2, 3, 0.25, 423.15, 8.0e6, 3259.66, -1287.0971, -4100.81, -4.1349),
    (2, 3, 0.50, 423.15, 8.0e6, 2751.76, -706.2933, -2441.60, -2.6569),
    (2, 3, 0.75, 423.15, 8.0e6, 2483.84, -339.8320, -1374.14, -1.7414),
    (3, 4, 0.50, 548.15, 2.0e6, 491.64, -512.7661, -1676.75, -1.2304),
    (3, 4, 0.25, 548.15, 8.0e6, 3525.82, -3623.4371, -11748.81, -10.6481),
    (3, 4, 0.50, 548.15, 8.0e6, 2820.63, -2363.0848, -7785.79, -6.7525),
    (3, 4, 0.75, 548.15, 8.0e6, 2363.49, -1472.5881, -5068.77, -4.4211),
]

@testset "Public scientific reference states" begin
    for row in PUBLIC_ROWS
        i, j, x1, T, P, rho, A, H, S = row
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1 - x1]
        m = [FLUIDS[k].m for k in ids]
        sigma = [FLUIDS[k].sigma for k in ids]
        epsilon = [FLUIDS[k].epsilon for k in ids]
        mass = [FLUIDS[k].mass for k in ids]
        kij = zeros(length(ids), length(ids))
        if i == 1 && j == 2
            kij[1, 2] = kij[2, 1] = 0.03
        end
        state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=2.0e-3, atol=0.02)
        @test isapprox(state.Ares_J_mol, A; rtol=2.0e-3, atol=0.1)
        @test isapprox(state.Hres_J_mol, H; rtol=5.0e-3, atol=0.5)
        @test isapprox(state.Sres_J_mol_K, S; rtol=5.0e-3, atol=0.01)
        @test isapprox(state.Z, P / (state.rho_mol_m3 * R * T); rtol=1.0e-8)
        direct = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test isapprox(direct.P_Pa, P; rtol=1.0e-8)
        @test isapprox(direct.Ares_J_mol, state.Ares_J_mol; rtol=1.0e-12)
    end
end

@testset "Limits, derivatives, ordering and validation" begin
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.37, 0.63]
    T, P = 298.15, 8.0e6

    zero_density = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test zero_density.P_Pa == 0
    @test zero_density.Z == 1
    @test zero_density.Ares_J_mol == 0

    dilute = evaluate_pressure(T, 1.0e-7, x, m, sigma, epsilon, kij)
    @test abs(dilute.Z - 1) < 1.0e-8

    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    rho = state.rho_mol_m3
    dr = rho * 1.0e-5
    ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, kij).Ares_J_mol / (R * T)
    am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, kij).Ares_J_mol / (R * T)
    @test isapprox(1 + rho * (ap - am) / (2 * dr), state.Z; rtol=1.0e-7)

    dt = T * 1.0e-5
    Atp = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    Atm = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(-(Atp - Atm) / (2 * dt), state.Sres_J_mol_K; rtol=1.0e-7, atol=1.0e-8)
    @test isapprox(state.Ares_J_mol + T * state.Sres_J_mol_K +
                   R * T * (state.Z - 1), state.Hres_J_mol; rtol=1.0e-12)

    permutation = [2, 1]
    swapped = evaluate_state(T, P, x[permutation], m[permutation],
                             sigma[permutation], epsilon[permutation],
                             mass[permutation], kij[permutation, permutation], "stable")
    @test isapprox(swapped.rho_mol_m3, rho; rtol=1.0e-10)
    @test isapprox(swapped.lnphi, state.lnphi[permutation]; rtol=1.0e-10, atol=1.0e-10)

    pure = evaluate_state(T, P, [1.0], [m[1]], [sigma[1]],
                          [epsilon[1]], [mass[1]], zeros(1, 1), "stable")
    endpoint = evaluate_state(T, P, [1.0, 0.0], m, sigma, epsilon, mass, kij, "stable")
    @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(endpoint.lnphi[1], pure.lnphi[1]; atol=1.0e-10)
    @test all(isfinite, endpoint.lnphi)
    @test isapprox(pure.lnphi[1], pure.Ares_J_mol / (R * T) +
                   pure.Z - 1 - log(pure.Z); atol=1.0e-12)

    @test_throws ArgumentError evaluate_pressure(0, rho, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(T, -1, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.2, 0.3], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, [-0.1, 1.1], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, sigma, epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(T, 0, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "unknown")
end

@testset "Titan phase roots and bubble equilibrium" begin
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "vapor")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    @test liquid.mechanically_stable && vapor.mechanically_stable

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1; atol=1.0e-14)
        @test all(t -> 0 < t < 1, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(110.0, bubble.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor, m, sigma, epsilon, mass, kij, "vapor")
        residual = log.(x) .+ l.lnphi .- log.(bubble.y_vapor) .- v.lnphi
        @test maximum(abs.(residual)) < 1.0e-6
        @test isapprox(l.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1.0e-8)
        @test isapprox(v.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1.0e-8)
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end