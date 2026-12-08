using Test
using PCSAFT

const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
)

function parameters(indices; interaction=0.0)
    c = [COMPONENTS[i] for i in indices]
    k = zeros(length(c), length(c))
    if length(c) == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return (
        m=[a.m for a in c],
        sigma=[a.sigma for a in c],
        epsilon=[a.epsilon for a in c],
        mass=[a.mass for a in c],
        kij=k,
    )
end

function state(T, P, x, q, phase="stable")
    return evaluate_state(T, P, x, q.m, q.sigma, q.epsilon, q.mass, q.kij, phase)
end

function pressure(T, rho, x, q)
    return evaluate_pressure(T, rho, x, q.m, q.sigma, q.epsilon, q.kij)
end

# Each row contains component indices, T/K, P/Pa, x1, kij, and the supplied
# public rho, Ares, Hres, Sres values. These data are used only by tests.
const PUBLIC_ROWS = [
    ((1,), 298.15, 1.0e6, 1.00, 0.000, 404.64, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1.0e7, 1.00, 0.000, 4062.73, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1.0e6, 1.00, 0.000, 411.07, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1.0e7, 1.00, 0.000, 4815.90, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1.0e6, 1.00, 0.000, 301.06, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1.0e7, 1.00, 0.000, 5864.61, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1.0e6, 1.00, 0.000, 243.31, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1.0e7, 1.00, 0.000, 4475.52, -5208.2323, -17111.90, -17.4778),
    ((1, 2), 298.15, 2.0e6, 0.50, 0.030, 822.09, -47.8709, -216.35, -0.4103),
    ((1, 2), 298.15, 8.0e6, 0.25, 0.030, 3561.67, -269.2326, -1067.81, -1.8976),
    ((1, 2), 298.15, 8.0e6, 0.50, 0.030, 3431.49, -177.2957, -837.18, -1.7182),
    ((1, 2), 298.15, 8.0e6, 0.75, 0.030, 3333.73, -103.8937, -651.16, -1.5698),
    ((2, 3), 423.15, 2.0e6, 0.50, 0.000, 596.37, -169.1060, -580.44, -0.5830),
    ((2, 3), 423.15, 8.0e6, 0.25, 0.000, 3259.66, -1287.0971, -4100.81, -4.1349),
    ((2, 3), 423.15, 8.0e6, 0.50, 0.000, 2751.76, -706.2933, -2441.60, -2.6569),
    ((2, 3), 423.15, 8.0e6, 0.75, 0.000, 2483.84, -339.8320, -1374.14, -1.7414),
    ((3, 4), 548.15, 2.0e6, 0.50, 0.000, 491.64, -512.7661, -1676.75, -1.2304),
    ((3, 4), 548.15, 8.0e6, 0.25, 0.000, 3525.82, -3623.4371, -11748.81, -10.6481),
    ((3, 4), 548.15, 8.0e6, 0.50, 0.000, 2820.63, -2363.0848, -7785.79, -6.7525),
    ((3, 4), 548.15, 8.0e6, 0.75, 0.000, 2363.49, -1472.5881, -5068.77, -4.4211),
]

@testset "Public reference states" begin
    for row in PUBLIC_ROWS
        ids, T, P, x1, k, rho, a, h, s = row
        q = parameters(ids; interaction=k)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        result = state(T, P, x, q)
        @test result.converged
        if result.converged
            @test isapprox(result.rho_mol_m3, rho; rtol=5.0e-4, atol=0.02)
            @test isapprox(result.Ares_J_mol, a; rtol=1.0e-3, atol=0.05)
            @test isapprox(result.Hres_J_mol, h; rtol=1.0e-3, atol=0.15)
            @test isapprox(result.Sres_J_mol_K, s; rtol=3.0e-3, atol=0.004)
            eos = pressure(T, result.rho_mol_m3, x, q)
            @test isapprox(eos.P_Pa, P; rtol=3.0e-8, atol=2.0e-5)
            @test isapprox(result.Z, P / (result.rho_mol_m3 * PCSAFT.R * T);
                           rtol=2.0e-14)
            @test isapprox(
                result.Hres_J_mol,
                result.Ares_J_mol + T * result.Sres_J_mol_K +
                    PCSAFT.R * T * (result.Z - 1.0);
                rtol=1.0e-11, atol=1.0e-9,
            )
            @test isapprox(
                sum(x .* result.lnphi),
                result.Gres_TP_J_mol / (PCSAFT.R * T);
                rtol=1.0e-11, atol=1.0e-12,
            )
        end
    end
end

@testset "Limits and derivatives" begin
    q = parameters((2, 3); interaction=0.017)
    x = [0.4, 0.6]
    T = 500.0
    rho = 1500.0
    ideal = pressure(T, 0.0, x, q)
    @test ideal.converged
    @test ideal.P_Pa == 0.0
    @test ideal.Z == 1.0
    @test ideal.Ares_J_mol == 0.0

    dilute = state(T, 1.0, x, q)
    @test dilute.converged
    @test abs(dilute.Z - 1.0) < 1.0e-6
    @test maximum(abs, dilute.lnphi) < 1.0e-6

    center = pressure(T, rho, x, q)
    dr = 0.01
    ap = pressure(T, rho + dr, x, q).Ares_J_mol / (PCSAFT.R * T)
    am = pressure(T, rho - dr, x, q).Ares_J_mol / (PCSAFT.R * T)
    @test isapprox(center.Z, 1.0 + rho * (ap - am) / (2.0 * dr);
                   rtol=2.0e-8, atol=1.0e-9)

    result = state(T, center.P_Pa, x, q)
    @test result.converged
    @test isapprox(result.rho_mol_m3, rho; rtol=2.0e-8)

    dt = 0.002
    atp = pressure(T + dt, rho, x, q).Ares_J_mol / (PCSAFT.R * (T + dt))
    atm = pressure(T - dt, rho, x, q).Ares_J_mol / (PCSAFT.R * (T - dt))
    hfinite = PCSAFT.R * T * (-T * (atp - atm) / (2.0 * dt) + center.Z - 1.0)
    @test isapprox(result.Hres_J_mol, hfinite; rtol=2.0e-7, atol=1.0e-5)

    # Independently differentiate total residual Helmholtz energy with respect
    # to mole numbers at fixed physical volume.
    volume = 1.0 / rho
    function total_reduced_helmholtz(n)
        nt = sum(n)
        e = pressure(T, nt / volume, n ./ nt, q)
        return nt * e.Ares_J_mol / (PCSAFT.R * T)
    end
    dn = 1.0e-5
    for i in 1:2
        np = copy(x)
        nm = copy(x)
        np[i] += dn
        nm[i] -= dn
        mu = (total_reduced_helmholtz(np) - total_reduced_helmholtz(nm)) / (2.0 * dn)
        @test isapprox(mu, result.lnphi[i] + log(result.Z);
                       rtol=2.0e-7, atol=1.0e-8)
    end

    reversed = evaluate_pressure(T, rho, reverse(x), reverse(q.m),
        reverse(q.sigma), reverse(q.epsilon), q.kij[[2, 1], [2, 1]])
    @test isapprox(reversed.P_Pa, center.P_Pa; rtol=1.0e-13)
end

@testset "Density branches and coexistence" begin
    q = parameters((3,))
    vapor = state(300.0, 1.0e5, [1.0], q, "vapor")
    liquid = state(300.0, 1.0e5, [1.0], q, "liquid")
    stable = state(300.0, 1.0e5, [1.0], q, "stable")
    @test vapor.converged && liquid.converged && stable.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    @test isapprox(stable.rho_mol_m3, vapor.rho_mol_m3; rtol=1.0e-9)

    qb = parameters((3, 4))
    x = [0.4, 0.6]
    bubble = bubble_point(330.0, x, qb.m, qb.sigma, qb.epsilon, qb.mass, qb.kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = state(330.0, bubble.P_Pa, x, qb, "liquid")
        v = state(330.0, bubble.P_Pa, bubble.y_vapor, qb, "vapor")
        @test l.converged && v.converged
        @test maximum(abs, log.(x) .+ l.lnphi .-
                      log.(bubble.y_vapor) .- v.lnphi) < 2.0e-6
    end

    endpoint = bubble_point(300.0, [1.0, 0.0],
        qb.m, qb.sigma, qb.epsilon, qb.mass, qb.kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        l = state(300.0, endpoint.P_Pa, [1.0, 0.0], qb, "liquid")
        v = state(300.0, endpoint.P_Pa, [1.0, 0.0], qb, "vapor")
        @test abs(l.lnphi[1] - v.lnphi[1]) < 2.0e-6
    end
end

@testset "Input validation" begin
    q = parameters((1, 2))
    @test_throws ArgumentError state(0.0, 1.0e5, [0.5, 0.5], q)
    @test_throws ArgumentError state(300.0, -1.0, [0.5, 0.5], q)
    @test_throws ArgumentError state(300.0, 1.0e5, [-0.1, 1.1], q)
    @test_throws ArgumentError state(300.0, 1.0e5, [0.4, 0.4], q)
    @test_throws ArgumentError state(300.0, 1.0e5, [1.0], q)
    @test_throws ArgumentError state(300.0, 1.0e5, [0.5, 0.5], q, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], q.m, q.sigma, q.epsilon, [0.0 0.1; 0.0 0.0])
    @test_throws DomainError pressure(300.0, 1.0e9, [0.5, 0.5], q)
end