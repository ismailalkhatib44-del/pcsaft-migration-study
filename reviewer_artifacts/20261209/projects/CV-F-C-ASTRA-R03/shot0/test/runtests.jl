using Test
using PCSAFT

const M = [1.2414, 1.0, 2.0020, 3.0576]
const SIG = [3.2992, 3.7039, 3.6184, 3.7983]
const EPS = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

function parameters(indices, k12=0.0)
    n = length(indices)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = k12
        k[2, 1] = k12
    end
    return (m=M[indices], sigma=SIG[indices], epsilon=EPS[indices],
            mass=MW[indices], kij=k)
end

const PARAMETERS = [
    parameters([1]), parameters([2]), parameters([3]), parameters([4]),
    parameters([1, 2], 0.030), parameters([2, 3]), parameters([3, 4])
]

# Public observations are validation fixtures only. No reference rows enter
# the implementation or its initial estimates.
# Columns: parameter set, T, P, x1, density, Z, Ares, Hres, Sres(T,rho).
const PUBLIC = [
    (1, 298.15, 1.0e6, 1.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 298.15, 1.0e7, 1.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 298.15, 1.0e6, 1.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 298.15, 1.0e7, 1.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 423.15, 1.0e6, 1.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 423.15, 1.0e7, 1.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 548.15, 1.0e6, 1.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 548.15, 1.0e7, 1.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (5, 298.15, 2.0e6, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (5, 298.15, 8.0e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (5, 298.15, 8.0e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (5, 298.15, 8.0e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (6, 423.15, 2.0e6, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (6, 423.15, 8.0e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (6, 423.15, 8.0e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (6, 423.15, 8.0e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (7, 548.15, 2.0e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (7, 548.15, 8.0e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (7, 548.15, 8.0e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (7, 548.15, 8.0e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

state(T, P, x, p, phase="stable") =
    evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.mass, p.kij, phase)

pressure(T, rho, x, p) =
    evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, p.kij)

@testset "Supplied public reference" begin
    for row in PUBLIC
        idx, T, P, x1, rho, Z, A, H, S = row
        p = PARAMETERS[idx]
        x = length(p.m) == 1 ? [1.0] : [x1, 1.0 - x1]
        s = state(T, P, x, p)
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, rho; rtol=3.0e-4, atol=0.02)
            @test isapprox(s.Z, Z; rtol=2.0e-4, atol=8.0e-5)
            @test isapprox(s.Ares_J_mol, A; rtol=1.0e-3, atol=0.01)
            @test isapprox(s.Hres_J_mol, H; rtol=1.0e-3, atol=0.05)
            @test isapprox(s.Sres_J_mol_K, S; rtol=1.0e-3, atol=0.001)
            q = pressure(T, s.rho_mol_m3, x, p)
            @test q.converged
            @test isapprox(q.P_Pa, P; rtol=2.0e-8)
            @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T);
                           atol=2.0e-11)
            @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                           s.Gres_J_mol; atol=2.0e-8)
        end
    end
end

@testset "Thermodynamic derivatives and symmetry" begin
    p = PARAMETERS[7]
    T, P, x = 450.0, 5.0e6, [0.35, 0.65]
    s = state(T, P, x, p)
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        h = 1.0e-5
        ap = pressure(T, rho * exp(h), x, p).Ares_J_mol / (R * T)
        am = pressure(T, rho * exp(-h), x, p).Ares_J_mol / (R * T)
        @test isapprox(s.Z, 1.0 + (ap - am) / (2.0 * h); atol=2.0e-7)
        dt = 0.002
        atp = pressure(T + dt, rho, x, p).Ares_J_mol / (R * (T + dt))
        atm = pressure(T - dt, rho, x, p).Ares_J_mol / (R * (T - dt))
        aT = (atp - atm) / (2.0 * dt)
        @test isapprox(s.Hres_J_mol, R * T * (-T * aT + s.Z - 1.0);
                       rtol=1.0e-7, atol=1.0e-4)
        sp = evaluate_state(T, P, reverse(x), reverse(p.m), reverse(p.sigma),
                            reverse(p.epsilon), reverse(p.mass),
                            p.kij[[2, 1], [2, 1]], "stable")
        @test sp.converged
        @test isapprox(sp.rho_mol_m3, rho; rtol=1.0e-10)
        @test isapprox(sp.lnphi, reverse(s.lnphi); atol=1.0e-10)
    end
    vacuum = pressure(300.0, 0.0, [0.5, 0.5], p)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0
end

@testset "Bubble equilibrium and pure endpoint" begin
    p = PARAMETERS[7]
    T, x = 300.0, [0.4, 0.6]
    b = bubble_point(T, x, p.m, p.sigma, p.epsilon, p.mass, p.kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = state(T, b.P_Pa, x, p, "liquid")
        v = state(T, b.P_Pa, b.y_vapor, p, "vapor")
        @test l.converged && v.converged
        @test isapprox(log.(x) + l.lnphi, log.(b.y_vapor) + v.lnphi;
                       atol=2.0e-6)
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=2.0e-6)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=2.0e-6)
    end
    bp = bubble_point(T, [1.0, 0.0], p.m, p.sigma, p.epsilon, p.mass, p.kij)
    @test bp.converged
    if bp.converged
        @test bp.y_vapor == [1.0, 0.0]
        lp = state(T, bp.P_Pa, [1.0, 0.0], p, "liquid")
        vp = state(T, bp.P_Pa, [1.0, 0.0], p, "vapor")
        @test isapprox(lp.lnphi[1], vp.lnphi[1]; atol=1.0e-6)
    end
end

@testset "Input validation" begin
    p = PARAMETERS[5]
    @test_throws ArgumentError state(0.0, 1.0e5, [0.5, 0.5], p)
    @test_throws ArgumentError state(300.0, 0.0, [0.5, 0.5], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [0.4, 0.4], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [-0.1, 1.1], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [1.0], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [0.5, 0.5], p, "unknown")
    @test_throws ArgumentError pressure(300.0, -1.0, [0.5, 0.5], p)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.5, 0.5], p.m, p.sigma, p.epsilon, [0.0 0.1; 0.2 0.0])
end