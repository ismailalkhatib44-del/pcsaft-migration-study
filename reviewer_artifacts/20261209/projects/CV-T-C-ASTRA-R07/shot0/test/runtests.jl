using Test
using TitanPCSAFT

const COMPONENTS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

function fixture(ids, interaction=0.0)
    cs = COMPONENTS[ids]
    n = length(ids)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return ([c.m for c in cs], [c.sigma for c in cs],
            [c.epsilon for c in cs], [c.mass for c in cs], k)
end

# Public EgiChem rows from the supplied packet, in PUB-01 ... PUB-20 order.
# Columns: rho, total Z, Ares, Hres, Sres at the same T and density.
const REFERENCE = [
    (404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public reference states" begin
    inputs = Tuple[]
    for (id, temperature) in ((1, 298.15), (2, 298.15),
                              (3, 423.15), (4, 548.15))
        for pressure in (1e6, 1e7)
            push!(inputs, (temperature, pressure, [1.0], [id], 0.0))
        end
    end
    for (ids, temperature, interaction) in
        (([1, 2], 298.15, 0.03),
         ([2, 3], 423.15, 0.0),
         ([3, 4], 548.15, 0.0))
        push!(inputs, (temperature, 2e6, [0.5, 0.5], ids, interaction))
        for fraction in (0.25, 0.5, 0.75)
            push!(inputs, (temperature, 8e6, [fraction, 1 - fraction],
                           ids, interaction))
        end
    end
    for (row, input) in enumerate(inputs)
        T, P, x, ids, interaction = input
        m, sigma, epsilon, mass, kij = fixture(ids, interaction)
        q = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        ref = REFERENCE[row]
        @test q.converged
        @test isapprox(q.rho_mol_m3, ref[1]; atol=0.08, rtol=2e-5)
        @test isapprox(q.Z, ref[2]; atol=8e-5, rtol=2e-5)
        @test isapprox(q.Ares_J_mol, ref[3]; atol=0.15, rtol=3e-5)
        @test isapprox(q.Hres_J_mol, ref[4]; atol=0.3, rtol=5e-5)
        @test isapprox(q.Sres_J_mol_K, ref[5]; atol=0.006, rtol=5e-5)
    end
end

@testset "Thermodynamic identities and input independence" begin
    m, sigma, epsilon, mass, kij = fixture([1, 2], 0.03)
    T, P, x = 298.15, 8e6, [0.37, 0.63]
    original = (copy(x), copy(m), copy(sigma), copy(epsilon), copy(kij))
    q = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    fixed = evaluate_pressure(T, q.rho_mol_m3, x, m, sigma, epsilon, kij)
    @test isapprox(fixed.P_Pa, P; rtol=2e-9, atol=1e-5)
    @test isapprox(fixed.Ares_J_mol, q.Ares_J_mol; rtol=1e-12)
    @test isapprox(q.Gres_J_mol,
                   R * T * sum(x .* q.lnphi); atol=1e-9)
    @test isapprox(q.Hres_J_mol - T * q.Sres_TP_J_mol_K,
                   q.Gres_J_mol; atol=1e-8)
    @test isapprox(q.Sres_TP_J_mol_K - q.Sres_J_mol_K,
                   R * log(q.Z); atol=1e-12)
    @test isapprox(q.rho_mass_kg_m3,
                   q.rho_mol_m3 * sum(x .* mass) / 1000; rtol=1e-14)
    @test x == original[1]
    @test m == original[2]
    @test sigma == original[3]
    @test epsilon == original[4]
    @test kij == original[5]

    rho = q.rho_mol_m3
    dr = rho * 1e-5
    aplus = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, kij).Ares_J_mol
    aminus = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(q.Z - 1, rho * (aplus - aminus) / (2 * dr * R * T);
                   rtol=2e-7, atol=1e-9)

    dt = T * 1e-5
    atplus = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    atminus = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(q.Sres_J_mol_K, -(atplus - atminus) / (2 * dt);
                   rtol=2e-7, atol=1e-8)

    reverse_state = evaluate_state(T, P, reverse(x), reverse(m),
        reverse(sigma), reverse(epsilon), reverse(mass), kij[end:-1:1, end:-1:1],
        "stable")
    @test isapprox(reverse_state.rho_mol_m3, q.rho_mol_m3; rtol=1e-11)
    @test isapprox(reverse(reverse_state.lnphi), q.lnphi; rtol=1e-10)

    vacuum = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test vacuum.P_Pa == 0
    @test vacuum.Z == 1
    @test vacuum.Ares_J_mol == 0
    dilute = evaluate_state(T, 0.01, x, m, sigma, epsilon, mass, kij, "vapor")
    @test isapprox(dilute.Z, 1; atol=1e-8)
    @test maximum(abs, dilute.lnphi) < 1e-8
end

@testset "Endpoint composition and phase branches" begin
    m, sigma, epsilon, mass, kij = fixture([1, 2], 0.03)
    endpoint = evaluate_state(298.15, 1e6, [0.0, 1.0],
        m, sigma, epsilon, mass, kij, "stable")
    mp, sp, ep, wp, kp = fixture([2])
    pure = evaluate_state(298.15, 1e6, [1.0], mp, sp, ep, wp, kp, "stable")
    @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1e-11)
    @test isapprox(endpoint.lnphi[2], pure.lnphi[1]; atol=1e-10)

    vapor = evaluate_state(110.0, 1e5, [1.0], mp, sp, ep, wp, kp, "vapor")
    liquid = evaluate_state(110.0, 1e5, [1.0], mp, sp, ep, wp, kp, "liquid")
    @test liquid.rho_mol_m3 > 10 * vapor.rho_mol_m3
    stable = evaluate_state(110.0, 1e5, [1.0], mp, sp, ep, wp, kp, "stable")
    @test isapprox(stable.Gres_J_mol,
                   min(vapor.Gres_J_mol, liquid.Gres_J_mol); atol=1e-6)
end

@testset "Binary bubble equilibrium" begin
    m, sigma, epsilon, mass, kij = fixture([1, 2], 0.03)
    T, x = 110.0, [0.2, 0.8]
    b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    @test b.P_Pa > 0
    @test isapprox(sum(b.y_vapor), 1.0; atol=2e-15)
    @test all(v -> 0 < v < 1, b.y_vapor)
    @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
    pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x, m, sigma, epsilon, kij)
    pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor,
                           m, sigma, epsilon, kij)
    @test isapprox(pl.P_Pa, b.P_Pa; rtol=5e-8, atol=1e-3)
    @test isapprox(pv.P_Pa, b.P_Pa; rtol=5e-8, atol=1e-3)
    l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
    v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, kij, "vapor")
    @test maximum(abs, log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi) < 1e-6
end

@testset "Validation" begin
    m, sigma, epsilon, mass, kij = fixture([1, 2], 0.03)
    @test_throws ArgumentError evaluate_state(0.0, 1e5, [0.5, 0.5],
        m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [0.5, 0.5],
        m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.2, 0.2],
        m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [-0.1, 1.1],
        m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.5, 0.5],
        m, sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [1.0],
        m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5, 0.5],
        m, sigma, epsilon, [0.0 0.03; 0.04 0.0])
    @test_throws ArgumentError evaluate_pressure(NaN, 100.0, [0.5, 0.5],
        m, sigma, epsilon, kij)
    @test_throws DomainError evaluate_pressure(300.0, 1e9, [0.5, 0.5],
        m, sigma, epsilon, kij)
end