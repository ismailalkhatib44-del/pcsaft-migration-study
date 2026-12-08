using Test
using PCSAFT

const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(ids, kval=0.0)
    cc = [COMPONENTS[i] for i in ids]
    n = length(cc)
    kk = zeros(n, n)
    if n == 2
        kk[1, 2] = kval
        kk[2, 1] = kval
    end
    return (
        m=[c.m for c in cc], sigma=[c.sigma for c in cc],
        epsilon=[c.epsilon for c in cc], mass=[c.mass for c in cc],
        kij=kk
    )
end

state(T, P, x, p, phase="stable") =
    evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.mass, p.kij, phase)

pressure(T, rho, x, p) =
    evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, p.kij)

# Supplied EgiChem rows, used only as validation data.
const REFERENCE = [
    404.64   0.9969   -7.9182     -68.22      -0.1768
    4062.73  0.9929   -50.5755    -608.18     -1.8113
    411.07   0.9813   -46.8815    -163.74     -0.2367
    4815.90  0.8376   -478.8895   -1693.05    -2.7223
    301.06   0.9441   -199.8159   -615.21     -0.5170
    5864.61  0.4847   -2836.5004  -8681.56    -9.5284
    243.31   0.9018   -462.6493   -1444.48    -0.9745
    4475.52  0.4903   -5208.2323  -17111.90   -17.4778
    822.09   0.9814   -47.8709    -216.35     -0.4103
    3561.67  0.9061   -269.2326   -1067.81    -1.8976
    3431.49  0.9405   -177.2957   -837.18     -1.7182
    3333.73  0.9680   -103.8937   -651.16     -1.5698
    596.37   0.9532   -169.1060   -580.44     -0.5830
    3259.66  0.6976   -1287.0971  -4100.81    -4.1349
    2751.76  0.8263   -706.2933   -2441.60    -2.6569
    2483.84  0.9155   -339.8320   -1374.14    -1.7414
    491.64   0.8926   -512.7661   -1676.75    -1.2304
    3525.82  0.4978   -3623.4371  -11748.81   -10.6481
    2820.63  0.6223   -2363.0848  -7785.79    -6.7525
    2363.49  0.7427   -1472.5881  -5068.77    -4.4211
]

@testset "Supplied public homogeneous states" begin
    cases = []
    for (id, T) in ((1, 298.15), (2, 298.15), (3, 423.15), (4, 548.15))
        for P in (1.0e6, 1.0e7)
            push!(cases, (T, P, [1.0], parameters([id])))
        end
    end
    for (ids, T, k) in (
        ([1, 2], 298.15, 0.03),
        ([2, 3], 423.15, 0.0),
        ([3, 4], 548.15, 0.0)
    )
        for (P, x1) in ((2.0e6, 0.5), (8.0e6, 0.25),
                        (8.0e6, 0.5), (8.0e6, 0.75))
            push!(cases, (T, P, [x1, 1 - x1], parameters(ids, k)))
        end
    end
    @test length(cases) == 20
    for (i, (T, P, x, p)) in enumerate(cases)
        s = state(T, P, x, p)
        @test s.converged
        actual = [s.rho_mol_m3, s.Z, s.Ares_J_mol,
                  s.Hres_J_mol, s.Sres_J_mol_K]
        for j in 1:5
            @test isapprox(actual[j], REFERENCE[i, j]; rtol=1.5e-3, atol=3.0e-4)
        end
        w = pressure(T, s.rho_mol_m3, x, p)
        @test w.converged
        @test isapprox(w.P_Pa, P; rtol=3.0e-7)
        @test isapprox(s.Z, P / (s.rho_mol_m3 * R * T); rtol=1.0e-13)
        @test isapprox(
            s.Hres_J_mol,
            s.Ares_J_mol + T * s.Sres_J_mol_K + R * T * (s.Z - 1);
            rtol=1.0e-11, atol=1.0e-9
        )
        @test isapprox(
            s.Gres_J_mol, R * T * sum(x .* s.lnphi);
            rtol=1.0e-10, atol=1.0e-8
        )
        @test isapprox(
            s.Gres_J_mol, s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
            rtol=1.0e-10, atol=1.0e-8
        )
    end
end

@testset "Differential identities and component symmetry" begin
    p = parameters([2, 3], 0.017)
    T = 320.0
    P = 5.0e6
    x = [0.37, 0.63]
    s = state(T, P, x, p)
    @test s.converged
    rho = s.rho_mol_m3
    h = rho * 2.0e-5
    ap = pressure(T, rho + h, x, p).Ares_J_mol / (R * T)
    am = pressure(T, rho - h, x, p).Ares_J_mol / (R * T)
    @test isapprox(s.Z, 1 + rho * (ap - am) / (2 * h); rtol=2.0e-7)

    dt = T * 2.0e-5
    atp = pressure(T + dt, rho, x, p).Ares_J_mol / (R * (T + dt))
    atm = pressure(T - dt, rho, x, p).Ares_J_mol / (R * (T - dt))
    hfd = R * T * (-T * (atp - atm) / (2 * dt) + s.Z - 1)
    @test isapprox(s.Hres_J_mol, hfd; rtol=2.0e-7, atol=1.0e-5)

    # Differentiate the extensive residual Helmholtz energy at fixed T,V.
    volume = 1 / rho
    dn = 2.0e-6
    for i in 1:2
        np = copy(x)
        nm = copy(x)
        np[i] += dn
        nm[i] -= dn
        function total_a(nvec)
            nt = sum(nvec)
            w = pressure(T, nt / volume, nvec ./ nt, p)
            return nt * w.Ares_J_mol / (R * T)
        end
        mu_fd = (total_a(np) - total_a(nm)) / (2 * dn)
        @test isapprox(mu_fd, s.lnphi[i] + log(s.Z); rtol=2.0e-7, atol=2.0e-7)
    end

    perm = [2, 1]
    r = evaluate_state(T, P, x[perm], p.m[perm], p.sigma[perm],
                       p.epsilon[perm], p.mass[perm], p.kij[perm, perm], "stable")
    @test r.converged
    @test isapprox(r.rho_mol_m3, rho; rtol=1.0e-10)
    @test isapprox(r.Hres_J_mol, s.Hres_J_mol; rtol=1.0e-10)
    @test all(isapprox.(r.lnphi, s.lnphi[perm]; rtol=1.0e-10, atol=1.0e-10))

    pure = state(T, P, [1.0], parameters([2]))
    endpoint = state(T, P, [1.0, 0.0], p)
    @test isapprox(pure.rho_mol_m3, endpoint.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(pure.lnphi[1], endpoint.lnphi[1]; rtol=1.0e-10)

    zero_state = pressure(T, 0.0, x, p)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = pressure(T, 1.0e-8, x, p)
    @test abs(dilute.Z - 1) < 1.0e-9
end

@testset "Bubble equilibrium closure" begin
    p = parameters([3, 4])
    T = 330.0
    x = [0.5, 0.5]
    b = bubble_point(T, x, p.m, p.sigma, p.epsilon, p.mass, p.kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-13)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = state(T, b.P_Pa, x, p, "liquid")
        v = state(T, b.P_Pa, b.y_vapor, p, "vapor")
        @test l.converged && v.converged
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=5.0e-6)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=5.0e-6)
        residual = log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi
        @test maximum(abs, residual) < 5.0e-6
    end

    p = parameters([2, 3])
    b = bubble_point(150.0, [1.0, 0.0], p.m, p.sigma, p.epsilon, p.mass, p.kij)
    @test b.converged
    if b.converged
        @test b.y_vapor == [1.0, 0.0]
        l = state(150.0, b.P_Pa, [1.0, 0.0], p, "liquid")
        v = state(150.0, b.P_Pa, [1.0, 0.0], p, "vapor")
        @test abs(l.lnphi[1] - v.lnphi[1]) < 2.0e-6
    end
end

@testset "Invalid inputs" begin
    p = parameters([2, 3])
    @test_throws ArgumentError state(-1.0, 1.0e5, [0.5, 0.5], p)
    @test_throws ArgumentError state(300.0, 0.0, [0.5, 0.5], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [0.4, 0.4], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [-0.1, 1.1], p)
    @test_throws DimensionMismatch state(300.0, 1.0e5, [1.0], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [0.5, 0.5], p, "unknown")
    @test_throws ArgumentError pressure(300.0, -1.0, [0.5, 0.5], p)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.5, 0.5], p.m, p.sigma, p.epsilon, [0.0 0.1; 0.0 0.0]
    )
end