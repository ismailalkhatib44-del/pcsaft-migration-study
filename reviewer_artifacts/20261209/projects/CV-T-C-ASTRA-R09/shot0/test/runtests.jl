using Test
using TitanPCSAFT

const COMPONENTS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

function parameters(ids, interaction=0.0)
    comps = COMPONENTS[ids]
    m = [c.m for c in comps]
    sigma = [c.sigma for c in comps]
    epsilon = [c.epsilon for c in comps]
    mass = [c.mass for c in comps]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return m, sigma, epsilon, mass, k
end

# Frozen public observations, used only in tests.
# T, P, component indices, x1, kij, molar density, Z, Ares, Hres, Sres(T,rho).
const PUBLIC_ROWS = [
    (298.15, 1e6, [1], 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, [1], 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, [2], 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, [2], 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, [3], 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, [3], 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, [4], 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, [4], 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, [1, 2], 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, [1, 2], 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, [1, 2], 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, [1, 2], 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, [2, 3], 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, [2, 3], 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, [2, 3], 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, [2, 3], 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, [3, 4], 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, [3, 4], 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, [3, 4], 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, [3, 4], 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Frozen public reference states" begin
    for row in PUBLIC_ROWS
        T, P, ids, x1, interaction, density, z, a, h, s = row
        m, sigma, epsilon, mass, k = parameters(ids, interaction)
        x = length(ids) == 1 ? [1.0] : [x1, 1 - x1]
        state = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, density; rtol=3e-4, atol=0.02)
        @test isapprox(state.Z, z; rtol=2e-4, atol=5.5e-5)
        @test isapprox(state.Ares_J_mol, a; rtol=5e-4, atol=0.02)
        @test isapprox(state.Hres_J_mol, h; rtol=1e-3, atol=0.15)
        @test isapprox(state.Sres_J_mol_K, s; rtol=1e-3, atol=0.005)
        fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, k)
        @test isapprox(fixed.P_Pa, P; rtol=2e-8)
        @test isapprox(state.rho_mass_kg_m3,
                       state.rho_mol_m3 * sum(x .* mass) / 1000; rtol=1e-13)
    end
end

@testset "Independent thermodynamic identities" begin
    T, P = 298.15, 8e6
    x = [0.3, 0.7]
    m, sigma, epsilon, mass, k = parameters([1, 2], 0.03)
    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    rho = state.rho_mol_m3
    a = state.Ares_J_mol / (R * T)

    delta = 1e-5
    plus = evaluate_pressure(T, rho * (1 + delta), x, m, sigma, epsilon, k)
    minus = evaluate_pressure(T, rho * (1 - delta), x, m, sigma, epsilon, k)
    z_from_a = 1 + (plus.Ares_J_mol - minus.Ares_J_mol) / (2 * delta * R * T)
    @test isapprox(state.Z, z_from_a; rtol=2e-7, atol=2e-8)

    dT = T * 1e-5
    ap = evaluate_pressure(T + dT, rho, x, m, sigma, epsilon, k).Ares_J_mol
    am = evaluate_pressure(T - dT, rho, x, m, sigma, epsilon, k).Ares_J_mol
    s_from_a = -(ap - am) / (2 * dT)
    @test isapprox(state.Sres_J_mol_K, s_from_a; rtol=2e-7, atol=1e-7)
    @test isapprox(state.Hres_J_mol,
                   state.Ares_J_mol + T * state.Sres_J_mol_K + R * T * (state.Z - 1);
                   rtol=1e-12)
    @test isapprox(state.Sres_PT_J_mol_K,
                   state.Sres_J_mol_K + R * log(state.Z); rtol=1e-12)
    @test isapprox(sum(x .* state.lnphi),
                   a + state.Z - 1 - log(state.Z); rtol=1e-11, atol=1e-12)

    # Chemical potentials by changing mole amounts at fixed volume and T.
    dn = 1e-5
    for i in 1:2
        np, nm = copy(x), copy(x)
        np[i] += dn
        nm[i] -= dn
        ntp, ntm = sum(np), sum(nm)
        pp = evaluate_pressure(T, rho * ntp, np ./ ntp, m, sigma, epsilon, k)
        pm = evaluate_pressure(T, rho * ntm, nm ./ ntm, m, sigma, epsilon, k)
        mu_fd = (ntp * pp.Ares_J_mol - ntm * pm.Ares_J_mol) / (2 * dn * R * T)
        @test isapprox(mu_fd, state.mu_res_over_RT[i]; rtol=2e-7, atol=2e-8)
    end

    perm = [2, 1]
    reordered = evaluate_state(T, P, x[perm], m[perm], sigma[perm],
                               epsilon[perm], mass[perm], k[perm, perm], "stable")
    @test isapprox(reordered.rho_mol_m3, rho; rtol=1e-11)
    @test isapprox(reordered.lnphi, state.lnphi[perm]; rtol=1e-10, atol=1e-11)
end

@testset "Ideal limit, branch selection, and validation" begin
    m, sigma, epsilon, mass, k = parameters([2])
    x = [1.0]
    zero_state = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, k)
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1e-7, x, m, sigma, epsilon, k)
    @test isapprox(dilute.Z, 1.0; atol=1e-9)

    vapor = evaluate_state(110.0, 1e5, x, m, sigma, epsilon, mass, k, "vapor")
    liquid = evaluate_state(110.0, 1e5, x, m, sigma, epsilon, mass, k, "liquid")
    stable = evaluate_state(110.0, 1e5, x, m, sigma, epsilon, mass, k, "stable")
    @test vapor.rho_mol_m3 < liquid.rho_mol_m3
    @test stable.Gres_PT_J_mol <= min(vapor.Gres_PT_J_mol, liquid.Gres_PT_J_mol) + 1e-7

    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.8], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, sigma, epsilon, mass, k, "unknown")
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, x, [1.0, 2.0], sigma, epsilon, k)

    m2, s2, e2, mass2, k2 = parameters([1, 2], 0.03)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
                                                 m2, s2, e2, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.1, 1.1],
                                                 m2, s2, e2, k2)
end

@testset "Binary bubble-point fugacity equality" begin
    T = 110.0
    x = [0.2, 0.8]
    m, sigma, epsilon, mass, k = parameters([1, 2], 0.03)
    bubble = bubble_point(T, x, m, sigma, epsilon, mass, k)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0
        @test all(t -> 0 <= t <= 1, bubble.y_vapor)
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-13)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(T, bubble.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        vapor = evaluate_state(T, bubble.P_Pa, bubble.y_vapor,
                               m, sigma, epsilon, mass, k, "vapor")
        residual = log.(x) .+ liquid.lnphi .-
                   log.(bubble.y_vapor) .- vapor.lnphi
        @test maximum(abs.(residual)) < 3e-6
        @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1e-8)
    end
end