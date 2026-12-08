using Test
using PCSAFT

const PARAMETERS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
]

function parameters(ids; interaction=0.0)
    p = PARAMETERS[ids]
    n = length(ids)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return (
        m=[v.m for v in p],
        sigma=[v.sigma for v in p],
        epsilon=[v.epsilon for v in p],
        masses=[v.mass for v in p],
        kij=k,
    )
end

function state(T, P, x, p, phase="stable")
    evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.masses, p.kij, phase)
end

function pressure(T, rho, x, p)
    evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, p.kij)
end

# Frozen public data are used only here, never by the EOS implementation.
# Columns: system, T/K, P/Pa, x1, rho/mol m^-3, Z, Ares/J mol^-1, Hres/J mol^-1.
const PUBLIC_ROWS = [
    (1, 298.15, 1.0e6, 1.00, 404.64, 0.9969, -7.9182, -68.22),
    (1, 298.15, 1.0e7, 1.00, 4062.73, 0.9929, -50.5755, -608.18),
    (2, 298.15, 1.0e6, 1.00, 411.07, 0.9813, -46.8815, -163.74),
    (2, 298.15, 1.0e7, 1.00, 4815.90, 0.8376, -478.8895, -1693.05),
    (3, 423.15, 1.0e6, 1.00, 301.06, 0.9441, -199.8159, -615.21),
    (3, 423.15, 1.0e7, 1.00, 5864.61, 0.4847, -2836.5004, -8681.56),
    (4, 548.15, 1.0e6, 1.00, 243.31, 0.9018, -462.6493, -1444.48),
    (4, 548.15, 1.0e7, 1.00, 4475.52, 0.4903, -5208.2323, -17111.90),
    (5, 298.15, 2.0e6, 0.50, 822.09, 0.9814, -47.8709, -216.35),
    (5, 298.15, 8.0e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81),
    (5, 298.15, 8.0e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18),
    (5, 298.15, 8.0e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16),
    (6, 423.15, 2.0e6, 0.50, 596.37, 0.9532, -169.1060, -580.44),
    (6, 423.15, 8.0e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81),
    (6, 423.15, 8.0e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60),
    (6, 423.15, 8.0e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14),
    (7, 548.15, 2.0e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75),
    (7, 548.15, 8.0e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81),
    (7, 548.15, 8.0e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79),
    (7, 548.15, 8.0e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77),
]

# Same-temperature, same-density residual entropies, J/(mol K).
const PUBLIC_ENTROPIES = [
    -0.1768, -1.8113, -0.2367, -2.7223,
    -0.5170, -9.5284, -0.9745, -17.4778,
    -0.4103, -1.8976, -1.7182, -1.5698,
    -0.5830, -4.1349, -2.6569, -1.7414,
    -1.2304, -10.6481, -6.7525, -4.4211,
]

@testset "Frozen public density, pressure, energy, and entropy rows" begin
    for (index, row) in enumerate(PUBLIC_ROWS)
        system, T, P, x1, rho, Z, A, H = row
        ids = system <= 4 ? [system] :
              system == 5 ? [1, 2] :
              system == 6 ? [2, 3] : [3, 4]
        p = parameters(ids; interaction=system == 5 ? 0.030 : 0.0)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        s = state(T, P, x, p)
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=3.0e-4, atol=0.02)
        @test isapprox(s.Z, Z; rtol=3.0e-4, atol=6.0e-5)
        @test isapprox(s.Ares_J_mol, A; rtol=2.0e-3, atol=0.03)
        @test isapprox(s.Hres_J_mol, H; rtol=2.0e-3, atol=0.2)
        @test isapprox(
            s.Sres_J_mol_K, PUBLIC_ENTROPIES[index];
            rtol=5.0e-3, atol=5.0e-3,
        )
        @test isapprox(s.P_Pa, P; rtol=1.0e-8, atol=1.0e-5)
        @test isapprox(
            s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
            s.Gres_J_mol; rtol=1.0e-11, atol=1.0e-9,
        )
        @test isapprox(
            T * s.Sres_J_mol_K,
            s.Hres_J_mol - R * T * (s.Z - 1.0) - s.Ares_J_mol;
            rtol=1.0e-11, atol=1.0e-9,
        )
        @test isapprox(
            s.Sres_TP_J_mol_K - s.Sres_J_mol_K,
            R * log(s.Z); rtol=1.0e-11, atol=1.0e-12,
        )
        @test isapprox(
            R * T * sum(x .* s.lnphi),
            s.Gres_J_mol; rtol=1.0e-11, atol=1.0e-9,
        )
    end
end

@testset "Zero density and hard-sphere limit" begin
    p = parameters([2])
    s = pressure(300.0, 0.0, [1.0], p)
    @test s.P_Pa == 0.0
    @test s.Z == 1.0
    @test s.Ares_J_mol == 0.0

    eta = 0.2
    sigma = 3.0
    d = 0.88 * sigma
    rho = eta / ((pi / 6.0) * d^3 * N_A * 1.0e-30)
    hs = evaluate_pressure(300.0, rho, [1.0], [1.0], [sigma], [0.0], zeros(1, 1))
    expected_Z = (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3
    expected_a = (4.0 * eta - 3.0 * eta^2) / (1.0 - eta)^2
    @test isapprox(hs.Z, expected_Z; rtol=1.0e-12)
    @test isapprox(hs.Ares_J_mol / (R * 300.0), expected_a; rtol=1.0e-12)
end

@testset "Independent thermodynamic derivatives" begin
    p = parameters([2, 3])
    T, P = 360.0, 4.0e6
    x = [0.4, 0.6]
    s = state(T, P, x, p)
    rho = s.rho_mol_m3

    dr = 1.0e-4 * rho
    ap = pressure(T, rho + dr, x, p).Ares_J_mol / (R * T)
    am = pressure(T, rho - dr, x, p).Ares_J_mol / (R * T)
    @test isapprox(s.Z, 1.0 + rho * (ap - am) / (2.0 * dr); rtol=2.0e-7)

    dt = 0.002
    atp = pressure(T + dt, rho, x, p).Ares_J_mol / (R * (T + dt))
    atm = pressure(T - dt, rho, x, p).Ares_J_mol / (R * (T - dt))
    aT = (atp - atm) / (2.0 * dt)
    hf = R * T * (-T * aT + s.Z - 1.0)
    sf = R * (-T * aT - s.Ares_J_mol / (R * T))
    @test isapprox(s.Hres_J_mol, hf; rtol=2.0e-7, atol=1.0e-5)
    @test isapprox(s.Sres_J_mol_K, sf; rtol=2.0e-7, atol=1.0e-7)
    @test isapprox(
        s.Sres_TP_J_mol_K, sf + R * log(s.Z);
        rtol=2.0e-7, atol=1.0e-7,
    )

    # Independently differentiate dimensional Helmholtz energy at fixed rho.
    Ap = pressure(T + dt, rho, x, p).Ares_J_mol
    Am = pressure(T - dt, rho, x, p).Ares_J_mol
    @test isapprox(
        s.Sres_J_mol_K, -(Ap - Am) / (2.0 * dt);
        rtol=2.0e-7, atol=1.0e-7,
    )

    function total_residual(n)
        total = sum(n)
        z = n / total
        total * pressure(T, rho * total, z, p).Ares_J_mol / (R * T)
    end
    dn = 1.0e-6
    for k in 1:2
        plus, minus = copy(x), copy(x)
        plus[k] += dn
        minus[k] -= dn
        mu = (total_residual(plus) - total_residual(minus)) / (2.0 * dn)
        @test isapprox(s.lnphi[k], mu - log(s.Z); rtol=2.0e-6, atol=2.0e-8)
    end
end

@testset "Parameter ordering and endpoints" begin
    p = parameters([1, 2]; interaction=0.030)
    x = [0.3, 0.7]
    s = state(290.0, 5.0e6, x, p)
    reverse_p = (
        m=reverse(p.m), sigma=reverse(p.sigma),
        epsilon=reverse(p.epsilon), masses=reverse(p.masses),
        kij=p.kij[[2, 1], [2, 1]],
    )
    r = state(290.0, 5.0e6, reverse(x), reverse_p)
    @test isapprox(s.rho_mol_m3, r.rho_mol_m3; rtol=1.0e-11)
    @test isapprox(s.lnphi, reverse(r.lnphi); rtol=1.0e-10, atol=1.0e-12)

    pure = state(300.0, 1.0e6, [1.0], parameters([2]))
    endpoint = state(300.0, 1.0e6, [0.0, 1.0], p)
    @test isapprox(pure.rho_mol_m3, endpoint.rho_mol_m3; rtol=1.0e-11)
    @test isapprox(pure.lnphi[1], endpoint.lnphi[2]; atol=1.0e-11)
end

@testset "Bubble equilibrium" begin
    p = parameters([3, 4])
    x = [0.4, 0.6]
    b = bubble_point(300.0, x, p.m, p.sigma, p.epsilon, p.masses, p.kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = state(300.0, b.P_Pa, x, p, "liquid")
        v = state(300.0, b.P_Pa, b.y_vapor, p, "vapor")
        @test maximum(abs, log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi) < 1.0e-6
    end

    methane = parameters([2])
    pure = bubble_point(
        150.0, [1.0], methane.m, methane.sigma, methane.epsilon,
        methane.masses, methane.kij,
    )
    @test pure.converged
    if pure.converged
        l = state(150.0, pure.P_Pa, [1.0], methane, "liquid")
        v = state(150.0, pure.P_Pa, [1.0], methane, "vapor")
        @test abs(l.lnphi[1] - v.lnphi[1]) < 1.0e-6
        @test l.rho_mol_m3 > v.rho_mol_m3
    end

    supercritical = bubble_point(
        300.0, [1.0], methane.m, methane.sigma, methane.epsilon,
        methane.masses, methane.kij,
    )
    @test !supercritical.converged
end

@testset "Input rejection" begin
    p = parameters([2])
    @test_throws ArgumentError state(0.0, 1.0e5, [1.0], p)
    @test_throws ArgumentError state(300.0, -1.0, [1.0], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [0.8], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [1.0], p, "unknown")
    @test_throws ArgumentError pressure(300.0, -1.0, [1.0], p)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 2.0], [3.0, 3.5],
        [100.0, 200.0], [0.0 0.1; 0.2 0.0],
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], [1.0], [3.0], [100.0], zeros(2, 2),
    )
end