using Test
using PCSAFT

const PARAMS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

function parameters(indices)
    p = PARAMS[indices]
    return ([z.m for z in p], [z.sigma for z in p],
            [z.epsilon for z in p], [z.mass for z in p])
end

# Component indices, Celsius, bar, x1, kij, rho, Z, Ares, Hres, Sres.
# These rounded public rows are validation data only.
const PUBLIC = [
    1 0 25 10 1.00 0.000 404.64 0.9969 -7.9182 -68.22 -0.1768;
    1 0 25 100 1.00 0.000 4062.73 0.9929 -50.5755 -608.18 -1.8113;
    2 0 25 10 1.00 0.000 411.07 0.9813 -46.8815 -163.74 -0.2367;
    2 0 25 100 1.00 0.000 4815.90 0.8376 -478.8895 -1693.05 -2.7223;
    3 0 150 10 1.00 0.000 301.06 0.9441 -199.8159 -615.21 -0.5170;
    3 0 150 100 1.00 0.000 5864.61 0.4847 -2836.5004 -8681.56 -9.5284;
    4 0 275 10 1.00 0.000 243.31 0.9018 -462.6493 -1444.48 -0.9745;
    4 0 275 100 1.00 0.000 4475.52 0.4903 -5208.2323 -17111.90 -17.4778;
    1 2 25 20 0.50 0.030 822.09 0.9814 -47.8709 -216.35 -0.4103;
    1 2 25 80 0.25 0.030 3561.67 0.9061 -269.2326 -1067.81 -1.8976;
    1 2 25 80 0.50 0.030 3431.49 0.9405 -177.2957 -837.18 -1.7182;
    1 2 25 80 0.75 0.030 3333.73 0.9680 -103.8937 -651.16 -1.5698;
    2 3 150 20 0.50 0.000 596.37 0.9532 -169.1060 -580.44 -0.5830;
    2 3 150 80 0.25 0.000 3259.66 0.6976 -1287.0971 -4100.81 -4.1349;
    2 3 150 80 0.50 0.000 2751.76 0.8263 -706.2933 -2441.60 -2.6569;
    2 3 150 80 0.75 0.000 2483.84 0.9155 -339.8320 -1374.14 -1.7414;
    3 4 275 20 0.50 0.000 491.64 0.8926 -512.7661 -1676.75 -1.2304;
    3 4 275 80 0.25 0.000 3525.82 0.4978 -3623.4371 -11748.81 -10.6481;
    3 4 275 80 0.50 0.000 2820.63 0.6223 -2363.0848 -7785.79 -6.7525;
    3 4 275 80 0.75 0.000 2363.49 0.7427 -1472.5881 -5068.77 -4.4211
]

@testset "Rounded public reference states" begin
    for row in eachrow(PUBLIC)
        ids = row[2] == 0 ? [Int(row[1])] : [Int(row[1]), Int(row[2])]
        m, s, e, mass = parameters(ids)
        x = length(ids) == 1 ? [1.0] : [row[5], 1.0 - row[5]]
        k = zeros(length(ids), length(ids))
        if length(ids) == 2
            k[1, 2] = k[2, 1] = row[6]
        end
        T, P = row[3] + 273.15, row[4] * 1.0e5
        q = evaluate_state(T, P, x, m, s, e, mass, k, "stable")
        @test q.converged
        @test isapprox(q.rho_mol_m3, row[7]; rtol=5.0e-4, atol=0.08)
        @test isapprox(q.Z, row[8]; rtol=5.0e-4, atol=6.0e-5)
        @test isapprox(q.Ares_J_mol, row[9]; rtol=5.0e-4, atol=0.06)
        @test isapprox(q.Hres_J_mol, row[10]; rtol=5.0e-4, atol=0.2)
        @test isapprox(q.Sres_J_mol_K, row[11]; rtol=1.0e-3, atol=0.003)
    end
end

@testset "Thermodynamic identities and derivatives" begin
    m, s, e, mass = parameters([1, 2])
    x, k = [0.37, 0.63], [0.0 0.03; 0.03 0.0]
    T, P = 298.15, 8.0e6
    q = evaluate_state(T, P, x, m, s, e, mass, k, "stable")
    @test q.converged
    p = evaluate_pressure(T, q.rho_mol_m3, x, m, s, e, k)
    @test p.converged
    @test isapprox(p.P_Pa, P; rtol=1.0e-8)
    @test isapprox(q.Z, P / (q.rho_mol_m3 * R * T); rtol=1.0e-8)
    @test isapprox(q.Gres_J_mol, q.Hres_J_mol - T * q.Sres_PT_J_mol_K;
                   rtol=1.0e-10, atol=1.0e-8)
    @test isapprox(sum(x .* q.lnphi), q.Gres_J_mol / (R * T);
                   rtol=1.0e-10, atol=1.0e-10)
    @test isapprox(q.Sres_PT_J_mol_K, q.Sres_J_mol_K + R * log(q.Z);
                   atol=1.0e-12)

    rho = q.rho_mol_m3
    drho = rho * 1.0e-5
    plus = evaluate_pressure(T, rho + drho, x, m, s, e, k)
    minus = evaluate_pressure(T, rho - drho, x, m, s, e, k)
    derivative = (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * drho)
    @test isapprox(q.Z, 1.0 + rho * derivative / (R * T); rtol=1.0e-7)
    @test isapprox(p.dP_drho, (plus.P_Pa - minus.P_Pa) / (2.0 * drho);
                   rtol=1.0e-7)

    dt = 0.002
    ap = evaluate_pressure(T + dt, rho, x, m, s, e, k).Ares_J_mol / (R * (T + dt))
    am = evaluate_pressure(T - dt, rho, x, m, s, e, k).Ares_J_mol / (R * (T - dt))
    da = (ap - am) / (2.0 * dt)
    @test isapprox(q.Hres_J_mol, R * T * (-T * da + q.Z - 1.0);
                   rtol=1.0e-7, atol=1.0e-5)

    # Chemical potentials from mole-number derivatives of total Ares
    # at fixed temperature and volume, independently of the x derivatives.
    n0 = copy(x)
    dn = 1.0e-5
    for i in 1:2
        np, nm = copy(n0), copy(n0)
        np[i] += dn
        nm[i] -= dn
        ntp, ntm = sum(np), sum(nm)
        fp = ntp * evaluate_pressure(T, rho * ntp, np ./ ntp, m, s, e, k).Ares_J_mol
        fm = ntm * evaluate_pressure(T, rho * ntm, nm ./ ntm, m, s, e, k).Ares_J_mol
        mu = (fp - fm) / (2.0 * dn * R * T)
        @test isapprox(q.lnphi[i], mu - log(q.Z); rtol=1.0e-6, atol=1.0e-8)
    end
end

@testset "Limits, relabeling, and validation" begin
    m, s, e, mass = parameters([2])
    ideal = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, zeros(1, 1))
    @test ideal.converged
    @test ideal.P_Pa == 0.0
    @test ideal.Z == 1.0
    @test ideal.Ares_J_mol == 0.0

    pure = evaluate_state(300.0, 1.0e6, [1.0], m, s, e, mass, zeros(1, 1), "stable")
    split = evaluate_state(300.0, 1.0e6, [0.3, 0.7],
                           repeat(m, 2), repeat(s, 2), repeat(e, 2),
                           repeat(mass, 2), zeros(2, 2), "stable")
    @test isapprox(pure.rho_mol_m3, split.rho_mol_m3; rtol=1.0e-10)
    @test all(isapprox(z, pure.lnphi[1]; atol=1.0e-10) for z in split.lnphi)

    m2, s2, e2, mass2 = parameters([1, 2])
    x, k = [0.21, 0.79], [0.0 0.03; 0.03 0.0]
    a = evaluate_state(290.0, 4.0e6, x, m2, s2, e2, mass2, k, "stable")
    b = evaluate_state(290.0, 4.0e6, reverse(x), reverse(m2), reverse(s2),
                       reverse(e2), reverse(mass2), k, "stable")
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-10)
    @test all(isapprox.(a.lnphi, reverse(b.lnphi); atol=1.0e-10))

    endpoint = evaluate_state(300.0, 1.0e6, [0.0, 1.0],
                              m2, s2, e2, mass2, k, "stable")
    @test endpoint.converged
    @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(endpoint.lnphi[2], pure.lnphi[1]; atol=1.0e-10)

    @test_throws ArgumentError evaluate_pressure(-1.0, 1.0, [1.0], m, s, e, zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.9], m, s, e, zeros(1, 1))
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, [1.0], m, s, e, zeros(2, 2))
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, s, e, mass, zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m, s, e, mass, zeros(1, 1), "unknown")
end

@testset "Binary bubble fugacity and pressure equality" begin
    m, s, e, mass = parameters([3, 4])
    T, x, k = 300.0, [0.4, 0.6], zeros(2, 2)
    b = bubble_point(T, x, m, s, e, mass, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, m, s, e, mass, k, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, s, e, mass, k, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                            log.(b.y_vapor) .- v.lnphi)) < 1.0e-7
        pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x, m, s, e, k)
        pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor, m, s, e, k)
        @test isapprox(pl.P_Pa, b.P_Pa; rtol=1.0e-8)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol=1.0e-8)
    end
end