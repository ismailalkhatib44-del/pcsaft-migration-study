using Test
using TitanPCSAFT

const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.2230, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.0300, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.1100, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.7700, mass=86.1754)
)

function inputs(ids, k=0.0)
    c = [COMPONENTS[i] for i in ids]
    n = length(c)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = kij[2, 1] = k
    end
    ([v.m for v in c], [v.sigma for v in c], [v.epsilon for v in c],
     [v.mass for v in c], kij)
end

# Supplied rounded public reference values; used only by tests.
# T/K, P/Pa, component indices, x1, kij, rho, Ares, Hres, Sres(T,V).
const PUBLIC_ROWS = (
    (298.15, 1e6, (1,), 1.0, 0.0, 404.64, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, (1,), 1.0, 0.0, 4062.73, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, (2,), 1.0, 0.0, 411.07, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, (2,), 1.0, 0.0, 4815.90, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, (3,), 1.0, 0.0, 301.06, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, (3,), 1.0, 0.0, 5864.61, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, (4,), 1.0, 0.0, 243.31, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, (4,), 1.0, 0.0, 4475.52, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, (1, 2), 0.50, 0.03, 822.09, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, (1, 2), 0.25, 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, (1, 2), 0.50, 0.03, 3431.49, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, (1, 2), 0.75, 0.03, 3333.73, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, (2, 3), 0.50, 0.0, 596.37, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, (2, 3), 0.25, 0.0, 3259.66, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, (2, 3), 0.50, 0.0, 2751.76, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, (2, 3), 0.75, 0.0, 2483.84, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, (3, 4), 0.50, 0.0, 491.64, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, (3, 4), 0.25, 0.0, 3525.82, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, (3, 4), 0.50, 0.0, 2820.63, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, (3, 4), 0.75, 0.0, 2363.49, -1472.5881, -5068.77, -4.4211)
)

@testset "Supplied public states" begin
    for row in PUBLIC_ROWS
        T, P, ids, x1, k, rho, A, H, S = row
        m, sig, e, mass, kij = inputs(ids, k)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        s = evaluate_state(T, P, x, m, sig, e, mass, kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=3e-4, atol=0.02)
        @test isapprox(s.Ares_J_mol, A; rtol=5e-4, atol=0.02)
        @test isapprox(s.Hres_J_mol, H; rtol=8e-4, atol=0.15)
        @test isapprox(s.Sres_J_mol_K, S; rtol=5e-3, atol=0.006)
        q = evaluate_pressure(T, s.rho_mol_m3, x, m, sig, e, kij)
        @test isapprox(q.P_Pa, P; rtol=4e-8)
        @test isapprox(s.Z, P / (s.rho_mol_m3 * R * T); rtol=4e-8)
    end
end

@testset "Thermodynamic derivatives and references" begin
    m, sig, e, mass, kij = inputs((1, 2), 0.03)
    x = [0.3, 0.7]
    T, rho = 245.0, 3200.0
    s = evaluate_density_state(T, rho, x, m, sig, e, mass, kij)
    dr = rho * 1e-5
    ap = evaluate_pressure(T, rho + dr, x, m, sig, e, kij).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sig, e, kij).Ares_J_mol
    @test isapprox(rho * (ap - am) / (2dr * R * T), s.Z - 1; atol=2e-8)

    dt = T * 1e-5
    atp = evaluate_pressure(T + dt, rho, x, m, sig, e, kij).Ares_J_mol
    atm = evaluate_pressure(T - dt, rho, x, m, sig, e, kij).Ares_J_mol
    @test isapprox(-(atp - atm) / (2dt), s.Sres_J_mol_K; atol=2e-6)
    @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                   R * T * sum(x .* s.lnphi); atol=2e-8)

    # Differentiate total residual Helmholtz energy with respect to mole
    # amounts at fixed V,T. This independently checks mixture chemical potentials.
    h = 1e-5
    for k in 1:2
        np, nm = copy(x), copy(x)
        np[k] += h
        nm[k] -= h
        Np, Nm = sum(np), sum(nm)
        Ap = Np * evaluate_pressure(T, rho * Np, np / Np, m, sig, e, kij).Ares_J_mol
        Am = Nm * evaluate_pressure(T, rho * Nm, nm / Nm, m, sig, e, kij).Ares_J_mol
        @test isapprox((Ap - Am) / (2h * R * T),
                       s.lnphi[k] + log(s.Z); atol=3e-8)
    end

    reversed = evaluate_density_state(T, rho, reverse(x), reverse(m),
        reverse(sig), reverse(e), reverse(mass), kij[[2, 1], [2, 1]])
    @test isapprox(reversed.Z, s.Z; atol=2e-13)
    @test isapprox(reverse(reversed.lnphi), s.lnphi; atol=2e-12)

    zero = evaluate_pressure(T, 0.0, x, m, sig, e, kij)
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0
end

@testset "Density branches" begin
    m, sig, e, mass, kij = inputs((2,))
    v = evaluate_state(150.0, 1e5, [1.0], m, sig, e, mass, kij, "vapor")
    l = evaluate_state(150.0, 1e5, [1.0], m, sig, e, mass, kij, "liquid")
    s = evaluate_state(150.0, 1e5, [1.0], m, sig, e, mass, kij, "stable")
    @test l.rho_mol_m3 > v.rho_mol_m3
    @test isapprox(s.rho_mol_m3, v.rho_mol_m3; rtol=1e-10)
    @test v.dP_drho_T > 0
    @test l.dP_drho_T > 0
end

@testset "Binary bubble and pure endpoint" begin
    m, sig, e, mass, kij = inputs((1, 2), 0.03)
    x = [0.2, 0.8]
    b = bubble_point(110.0, x, m, sig, e, mass, kij)
    @test b.converged
    @test isapprox(sum(b.y_vapor), 1.0; atol=2e-15)
    @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
    l = evaluate_state(110.0, b.P_Pa, x, m, sig, e, mass, kij, "liquid")
    v = evaluate_state(110.0, b.P_Pa, b.y_vapor, m, sig, e, mass, kij, "vapor")
    @test maximum(abs.(log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi)) < 3e-6

    endpoint = bubble_point(150.0, [0.0, 1.0], m, sig, e, mass, kij)
    @test endpoint.converged
    @test endpoint.y_vapor == [0.0, 1.0]
    @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
end

@testset "Input rejection" begin
    m, sig, e, mass, kij = inputs((1, 2), 0.03)
    @test_throws ArgumentError evaluate_state(0.0, 1e5, [0.5, 0.5],
        m, sig, e, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [0.5, 0.5],
        m, sig, e, mass, kij, "stable")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.4, 0.4],
        m, sig, e, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [0.5, 0.5],
        m, sig, e, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
        [0.0, 1.0], sig, e, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
        m, sig, e, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.5, 0.5],
        m, sig, e, mass, kij, "unknown")
end