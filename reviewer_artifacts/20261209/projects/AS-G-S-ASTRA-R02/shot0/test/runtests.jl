using Test
using PCSAFTModern

const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(indices, interaction=0.0)
    c = [COMPONENTS[i] for i in indices]
    n = length(c)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return ([v.m for v in c], [v.sigma for v in c],
        [v.epsilon for v in c], [v.mass for v in c], k)
end

@testset "Differential algebra" begin
    j = PCSAFTModern.Jet(0.3, 1.0, 0.0)
    f = log1p(j)^2
    @test f.v ≈ log1p(0.3)^2
    @test f.d ≈ 2 * log1p(0.3) / 1.3
    @test f.dd ≈ 2 * (1 - log1p(0.3)) / 1.3^2
    e = exp(j) / (1 + j)
    @test e.d ≈ exp(0.3) * 0.3 / 1.3^2
    z = PCSAFTModern.Jet(0.0, 1.0, 0.0)^2
    @test z.v == 0 && z.d == 0 && z.dd == 2
end

@testset "Input validation and ideal limit" begin
    m, s, e, mass, k = parameters([2])
    q = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, k)
    @test q.converged
    @test q.P_Pa == 0
    @test q.Z == 1
    @test q.Ares_J_mol == 0
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.8], m, s, e, k)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, s, e, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, s, e, mass, k, "solid")
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, [1.0], [1.0, 2.0], s, e, k)
    m, s, e, mass, k = parameters([1, 2], 0.03)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.1, 1.1], m, s, e, k)
    bad = copy(k)
    bad[1, 2] = 0.1
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5], m, s, e, bad)
end

# Supplied public rows. Temperatures are K; pressures below are bar.
# Entropies use the public table's same-density ideal reference.
const PUBLIC_ROWS = (
    ((1,), 298.15, 10.0, 1.00, 0.000, 404.64, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 100.0, 1.00, 0.000, 4062.73, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 10.0, 1.00, 0.000, 411.07, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 100.0, 1.00, 0.000, 4815.90, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 10.0, 1.00, 0.000, 301.06, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 100.0, 1.00, 0.000, 5864.61, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 10.0, 1.00, 0.000, 243.31, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 100.0, 1.00, 0.000, 4475.52, -5208.2323, -17111.90, -17.4778),
    ((1, 2), 298.15, 20.0, 0.50, 0.030, 822.09, -47.8709, -216.35, -0.4103),
    ((1, 2), 298.15, 80.0, 0.25, 0.030, 3561.67, -269.2326, -1067.81, -1.8976),
    ((1, 2), 298.15, 80.0, 0.50, 0.030, 3431.49, -177.2957, -837.18, -1.7182),
    ((1, 2), 298.15, 80.0, 0.75, 0.030, 3333.73, -103.8937, -651.16, -1.5698),
    ((2, 3), 423.15, 20.0, 0.50, 0.000, 596.37, -169.1060, -580.44, -0.5830),
    ((2, 3), 423.15, 80.0, 0.25, 0.000, 3259.66, -1287.0971, -4100.81, -4.1349),
    ((2, 3), 423.15, 80.0, 0.50, 0.000, 2751.76, -706.2933, -2441.60, -2.6569),
    ((2, 3), 423.15, 80.0, 0.75, 0.000, 2483.84, -339.8320, -1374.14, -1.7414),
    ((3, 4), 548.15, 20.0, 0.50, 0.000, 491.64, -512.7661, -1676.75, -1.2304),
    ((3, 4), 548.15, 80.0, 0.25, 0.000, 3525.82, -3623.4371, -11748.81, -10.6481),
    ((3, 4), 548.15, 80.0, 0.50, 0.000, 2820.63, -2363.0848, -7785.79, -6.7525),
    ((3, 4), 548.15, 80.0, 0.75, 0.000, 2363.49, -1472.5881, -5068.77, -4.4211)
)

@testset "Twenty supplied public states" begin
    for row in PUBLIC_ROWS
        indices, T, pbar, x1, interaction, rho, A, H, S = row
        m, sigma, epsilon, mass, k = parameters(indices, interaction)
        x = length(indices) == 1 ? [1.0] : [x1, 1 - x1]
        state = evaluate_state(T, pbar * 1e5, x, m, sigma, epsilon, mass, k, "stable")
        @test state.converged
        if state.converged
            @test isapprox(state.rho_mol_m3, rho; rtol=2e-3, atol=0.02)
            @test isapprox(state.Ares_J_mol, A; rtol=3e-3, atol=0.03)
            @test isapprox(state.Hres_J_mol, H; rtol=3e-3, atol=0.1)
            @test isapprox(state.Sres_J_mol_K, S; rtol=3e-3, atol=0.002)
            @test isapprox(state.Z, pbar * 1e5 / (state.rho_mol_m3 * R * T); rtol=3e-9)
        end
    end
end

@testset "Thermodynamic consistency and permutation" begin
    m, sigma, epsilon, mass, k = parameters([2, 3], 0.017)
    T, P, x = 330.0, 3.0e6, [0.37, 0.63]
    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    @test state.converged
    if state.converged
        rho = state.rho_mol_m3
        h = rho * 2e-5
        plus = evaluate_pressure(T, rho + h, x, m, sigma, epsilon, k)
        minus = evaluate_pressure(T, rho - h, x, m, sigma, epsilon, k)
        da = (plus.Ares_J_mol - minus.Ares_J_mol) / (2 * h)
        @test isapprox(P, rho * R * T + rho^2 * da; rtol=2e-7)
        dt = T * 2e-5
        ap = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, k).Ares_J_mol
        am = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, k).Ares_J_mol
        @test isapprox(state.Sres_J_mol_K, -(ap - am) / (2 * dt); rtol=2e-7, atol=1e-7)
        @test isapprox(state.Hres_J_mol - T * state.Sres_TP_J_mol_K,
            state.Gres_J_mol; rtol=1e-12, atol=1e-9)
        @test isapprox(sum(x .* state.lnphi),
            state.Gres_J_mol / (R * T); rtol=1e-12, atol=1e-12)

        perm = [2, 1]
        swapped = evaluate_state(T, P, x[perm], m[perm], sigma[perm],
            epsilon[perm], mass[perm], k[perm, perm], "stable")
        @test swapped.converged
        @test isapprox(swapped.rho_mol_m3, rho; rtol=1e-10)
        @test isapprox(swapped.lnphi[perm], state.lnphi; rtol=1e-10, atol=1e-11)

        # Differentiate extensive residual Helmholtz energy with respect
        # to component mole amounts at fixed T and total volume.
        volume = 1 / rho
        for i in 1:2
            dn = 1e-5
            np = copy(x)
            nm = copy(x)
            np[i] += dn
            nm[i] -= dn
            ntp, ntm = sum(np), sum(nm)
            fp = ntp * evaluate_pressure(T, ntp / volume, np / ntp,
                m, sigma, epsilon, k).Ares_J_mol
            fm = ntm * evaluate_pressure(T, ntm / volume, nm / ntm,
                m, sigma, epsilon, k).Ares_J_mol
            mu = (fp - fm) / (2 * dn * R * T)
            @test isapprox(mu - log(state.Z), state.lnphi[i]; rtol=2e-7, atol=2e-8)
        end
    end
end

@testset "Bubble point and pure endpoint" begin
    m, sigma, epsilon, mass, k = parameters([3, 4])
    T, x = 300.0, [0.4, 0.6]
    bubble = bubble_point(T, x, m, sigma, epsilon, mass, k)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=2e-15)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(T, bubble.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(T, bubble.P_Pa, bubble.y_vapor, m, sigma, epsilon, mass, k, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) + l.lnphi - log.(bubble.y_vapor) - v.lnphi)) < 1e-7
        @test isapprox(l.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1e-9)
        @test isapprox(v.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1e-9)
    end
    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end