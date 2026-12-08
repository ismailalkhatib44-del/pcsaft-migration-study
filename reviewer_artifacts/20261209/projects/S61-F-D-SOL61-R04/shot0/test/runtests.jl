using Test
using StandalonePCSAFT

const PC = StandalonePCSAFT
const GAS_R = PC.R

# Fixtures are used only for validation; the implementation has no compound table.
const COMPONENTS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]
const SYSTEMS = [
    ([1], 0.0), ([2], 0.0), ([3], 0.0), ([4], 0.0),
    ([1, 2], 0.030), ([2, 3], 0.0), ([3, 4], 0.0)
]

function parameters(system, x1)
    ids, interaction = SYSTEMS[system]
    cs = COMPONENTS[ids]
    x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    (x=x, m=[c.m for c in cs], sigma=[c.sigma for c in cs],
     epsilon=[c.epsilon for c in cs], mass=[c.mass for c in cs], kij=k)
end

# system, T/K, P/bar, x1, rho/(mol/m3), Z, A/(J/mol), H/(J/mol), S/(J/mol/K)
const PUBLIC_ROWS = [
    (1, 298.15, 10.0, 1.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 298.15, 100.0, 1.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 298.15, 10.0, 1.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 298.15, 100.0, 1.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 423.15, 10.0, 1.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 423.15, 100.0, 1.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 548.15, 10.0, 1.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 548.15, 100.0, 1.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (5, 298.15, 20.0, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (5, 298.15, 80.0, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (5, 298.15, 80.0, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (5, 298.15, 80.0, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (6, 423.15, 20.0, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (6, 423.15, 80.0, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (6, 423.15, 80.0, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (6, 423.15, 80.0, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (7, 548.15, 20.0, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (7, 548.15, 80.0, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (7, 548.15, 80.0, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (7, 548.15, 80.0, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Supplied public states" begin
    for (system, T, Pbar, x1, rho, Z, A, H, S) in PUBLIC_ROWS
        q = parameters(system, x1)
        P = Pbar * 1.0e5
        s = evaluate_state(T, P, q.x, q.m, q.sigma, q.epsilon,
                           q.mass, q.kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=2.0e-4, atol=0.02)
        @test isapprox(s.Z, Z; rtol=0.0, atol=1.0e-4)
        @test isapprox(s.Ares_J_mol, A; rtol=2.0e-4, atol=0.003)
        @test isapprox(s.Hres_J_mol, H; rtol=5.0e-4, atol=0.03)
        @test isapprox(s.Sres_J_mol_K, S; rtol=5.0e-4, atol=0.0003)
        @test isapprox(P, s.rho_mol_m3 * GAS_R * T * s.Z; rtol=1.0e-12)
        @test isapprox(s.Hres_J_mol,
                       s.Ares_J_mol + T * s.Sres_J_mol_K +
                       GAS_R * T * (s.Z - 1.0); atol=1.0e-8)
        @test isapprox(s.Gres_J_mol,
                       s.Hres_J_mol - T * s.Sres_TP_J_mol_K; atol=1.0e-8)
        @test isapprox(sum(q.x .* s.lnphi),
                       s.Gres_J_mol / (GAS_R * T); atol=1.0e-11)
        fixed = evaluate_pressure(T, s.rho_mol_m3, q.x, q.m,
                                  q.sigma, q.epsilon, q.kij)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=2.0e-8, atol=1.0e-4)
        @test isapprox(fixed.Ares_J_mol, s.Ares_J_mol; atol=1.0e-8)
    end
end

@testset "Dilute and zero-density limits" begin
    q = parameters(2, 1.0)
    z = evaluate_pressure(500.0, 0.0, q.x, q.m, q.sigma, q.epsilon, q.kij)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
    d = evaluate_pressure(500.0, 1.0e-6, q.x, q.m,
                          q.sigma, q.epsilon, q.kij)
    @test d.converged
    @test isapprox(d.Z, 1.0; atol=1.0e-8)
end

@testset "Independent derivative checks" begin
    q = parameters(6, 0.4)
    T = 423.15
    rho = 1500.0
    temp, x, model = PC._validated(T, q.x, q.m, q.sigma, q.epsilon, q.kij)
    a = PC._all_jet(temp, rho, x, model)
    hr = 0.01
    rp = evaluate_pressure(T, rho + hr, x, q.m, q.sigma, q.epsilon, q.kij)
    rm = evaluate_pressure(T, rho - hr, x, q.m, q.sigma, q.epsilon, q.kij)
    r0 = evaluate_pressure(T, rho, x, q.m, q.sigma, q.epsilon, q.kij)
    derivative = (rp.Ares_J_mol - rm.Ares_J_mol) / (2.0 * hr * GAS_R * T)
    @test isapprox(a.g[2], derivative; rtol=1.0e-7, atol=1.0e-12)
    @test isapprox(r0.Z, 1.0 + rho * derivative; rtol=1.0e-7)
    c = PC._prepare(T, x, model)
    point = PC._pressure_at_eta(rho * c.factor, T, c)
    pressure_slope = (rp.P_Pa - rm.P_Pa) / (2.0 * hr)
    @test isapprox(pressure_slope, GAS_R * T * point.D; rtol=1.0e-7)

    ht = 0.002
    tp = evaluate_pressure(T + ht, rho, x, q.m, q.sigma, q.epsilon, q.kij)
    tm = evaluate_pressure(T - ht, rho, x, q.m, q.sigma, q.epsilon, q.kij)
    at = (tp.Ares_J_mol / (GAS_R * (T + ht)) -
          tm.Ares_J_mol / (GAS_R * (T - ht))) / (2.0 * ht)
    @test isapprox(a.g[1], at; rtol=1.0e-7, atol=1.0e-11)

    hx = 1.0e-5
    for k in eachindex(x)
        xp = copy(x)
        xm = copy(x)
        xp[k] += hx
        xm[k] -= hx
        cp = PC._prepare(T, xp, model)
        cm = PC._prepare(T, xm, model)
        ap = PC._energy(rho * cp.factor, cp)
        am = PC._energy(rho * cm.factor, cm)
        ax = (ap - am) / (2.0 * hx)
        @test isapprox(a.g[k + 2], ax; rtol=2.0e-7, atol=1.0e-9)
    end
end

@testset "Component ordering" begin
    q = parameters(6, 0.3)
    s = evaluate_state(423.15, 8.0e6, q.x, q.m, q.sigma, q.epsilon,
                       q.mass, q.kij, "stable")
    order = [2, 1]
    t = evaluate_state(423.15, 8.0e6, q.x[order], q.m[order],
                       q.sigma[order], q.epsilon[order],
                       q.mass[order], q.kij[order, order], "stable")
    @test s.converged && t.converged
    @test isapprox(s.rho_mol_m3, t.rho_mol_m3; rtol=1.0e-9)
    @test isapprox(s.Hres_J_mol, t.Hres_J_mol; rtol=1.0e-9)
    @test isapprox(s.lnphi[order], t.lnphi; rtol=1.0e-8, atol=1.0e-10)
end

@testset "Bubble-point consistency" begin
    q = parameters(7, 0.4)
    T = 350.0
    b = bubble_point(T, q.x, q.m, q.sigma, q.epsilon, q.mass, q.kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-12)
        @test all(y -> 0.0 < y < 1.0, b.y_vapor)
        l = evaluate_state(T, b.P_Pa, q.x, q.m, q.sigma, q.epsilon,
                           q.mass, q.kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, q.m, q.sigma, q.epsilon,
                           q.mass, q.kij, "vapor")
        @test l.converged && v.converged
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-7)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-7)
        @test maximum(abs.(log.(q.x) .+ l.lnphi .-
                           log.(b.y_vapor) .- v.lnphi)) < 2.0e-6
    end

    pure = parameters(6, 1.0)
    b = bubble_point(150.0, pure.x, pure.m, pure.sigma,
                    pure.epsilon, pure.mass, pure.kij)
    @test b.converged
    if b.converged
        @test b.y_vapor == [1.0, 0.0]
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(150.0, b.P_Pa, pure.x, pure.m, pure.sigma,
                           pure.epsilon, pure.mass, pure.kij, "liquid")
        v = evaluate_state(150.0, b.P_Pa, pure.x, pure.m, pure.sigma,
                           pure.epsilon, pure.mass, pure.kij, "vapor")
        @test l.converged && v.converged
        @test abs(l.lnphi[1] - v.lnphi[1]) < 2.0e-6
    end
end

@testset "Invalid inputs and unsuccessful states" begin
    q = parameters(2, 1.0)
    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e5, q.x, q.m, q.sigma, q.epsilon, q.mass, q.kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, q.x, q.m, q.sigma, q.epsilon, q.mass, q.kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [0.5], q.m, q.sigma, q.epsilon, q.mass, q.kij, "stable")
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 1.0, [1.0], [1.0, 2.0], q.sigma, q.epsilon, q.kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, q.x, q.m, q.sigma, q.epsilon, q.kij)
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, q.x, q.m, q.sigma, q.epsilon, q.mass, q.kij, "unknown")
    @test_throws DomainError evaluate_pressure(
        300.0, 1.0e8, q.x, q.m, q.sigma, q.epsilon, q.kij)
    t = parameters(5, 0.5)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, t.x, t.m, t.sigma, t.epsilon, [0.0 0.1; 0.0 0.0])
    failed = evaluate_state(300.0, 1.0e30, q.x, q.m, q.sigma,
                            q.epsilon, q.mass, q.kij, "stable")
    @test !failed.converged
    supercritical = bubble_point(500.0, q.x, q.m, q.sigma,
                                 q.epsilon, q.mass, q.kij)
    @test !supercritical.converged
end