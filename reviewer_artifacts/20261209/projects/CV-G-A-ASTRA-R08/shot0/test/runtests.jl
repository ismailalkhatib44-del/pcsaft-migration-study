using Test
using PCSAFT

const PAR = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function inputs(ids, x, k=0.0)
    n = length(ids)
    m = [PAR[i].m for i in ids]
    s = [PAR[i].sigma for i in ids]
    e = [PAR[i].epsilon for i in ids]
    mass = [PAR[i].mass for i in ids]
    K = zeros(n, n)
    if n == 2
        K[1, 2] = K[2, 1] = k
    end
    return (; x, m, s, e, mass, K)
end

state(T, P, a; phase="stable") =
    evaluate_state(T, P, a.x, a.m, a.s, a.e, a.mass, a.K, phase)
pressure(T, rho, a) =
    evaluate_pressure(T, rho, a.x, a.m, a.s, a.e, a.K)

# Public numerical references appear only in tests, never in EOS code.
const STATES = [
    (1, 0, 298.15, 1e6, 1.00, 0.00, 404.64, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1e7, 1.00, 0.00, 4062.73, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1e6, 1.00, 0.00, 411.07, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1e7, 1.00, 0.00, 4815.90, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1e6, 1.00, 0.00, 301.06, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1e7, 1.00, 0.00, 5864.61, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1e6, 1.00, 0.00, 243.31, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1e7, 1.00, 0.00, 4475.52, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2e6, 0.50, 0.03, 822.09, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8e6, 0.25, 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8e6, 0.50, 0.03, 3431.49, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8e6, 0.75, 0.03, 3333.73, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2e6, 0.50, 0.00, 596.37, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8e6, 0.25, 0.00, 3259.66, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8e6, 0.50, 0.00, 2751.76, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8e6, 0.75, 0.00, 2483.84, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2e6, 0.50, 0.00, 491.64, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8e6, 0.25, 0.00, 3525.82, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8e6, 0.50, 0.00, 2820.63, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8e6, 0.75, 0.00, 2363.49, -1472.5881, -5068.77, -4.4211)
]

@testset "Public homogeneous states" begin
    for row in STATES
        i, j, T, P, x1, k, rho, ar, hr, sr = row
        a = j == 0 ? inputs([i], [1.0]) : inputs([i, j], [x1, 1.0-x1], k)
        v = state(T, P, a)
        @test v.converged
        @test isapprox(v.rho_mol_m3, rho; rtol=1e-3, atol=0.02)
        @test isapprox(v.Ares_J_mol, ar; rtol=1e-3, atol=0.05)
        @test isapprox(v.Hres_J_mol, hr; rtol=1e-3, atol=0.1)
        @test isapprox(v.Sres_J_mol_K, sr; rtol=1e-3, atol=0.003)
        @test isapprox(v.Z, P/(v.rho_mol_m3*R*T); rtol=3e-8)
        q = pressure(T, v.rho_mol_m3, a)
        @test q.converged
        @test isapprox(q.P_Pa, P; rtol=3e-8)
        @test isapprox(v.Gres_J_mol, R*T*sum(a.x .* v.lnphi); atol=1e-8, rtol=1e-10)
        @test isapprox(v.Gres_J_mol, v.Hres_J_mol-T*v.Sres_TP_J_mol_K;
                       atol=1e-8, rtol=1e-10)
    end
end

@testset "Public fugacity coefficients" begin
    refs = [
        (9, 0.99638409300051378, 0.96594491322778897),
        (10, 1.0085434844332986, 0.86816902826881492),
        (11, 0.99261692620723663, 0.87639600879985691),
        (12, 0.98428009751892209, 0.8886797414182882),
        (13, 1.0040696264200901, 0.90671171562744468),
        (14, 1.137034581456116, 0.63532219578890803)
    ]
    for (idx, f1, f2) in refs
        i, j, T, P, x1, k = STATES[idx][1:6]
        a = inputs([i, j], [x1, 1.0-x1], k)
        v = state(T, P, a)
        @test v.converged
        @test isapprox(v.phi[1], f1; rtol=0.001, atol=1e-5)
        @test isapprox(v.phi[2], f2; rtol=0.001, atol=1e-5)
    end
end

@testset "Thermodynamic derivatives and invariance" begin
    a = inputs([1, 2], [0.4, 0.6], 0.03)
    T, rho = 300.0, 1650.0
    dr = rho*1e-5
    q = pressure(T, rho, a)
    ap = pressure(T, rho+dr, a).Ares_J_mol/(R*T)
    am = pressure(T, rho-dr, a).Ares_J_mol/(R*T)
    @test isapprox(q.Z, 1.0+rho*(ap-am)/(2dr); rtol=1e-8)
    dt = T*1e-5
    atp = pressure(T+dt, rho, a).Ares_J_mol/(R*(T+dt))
    atm = pressure(T-dt, rho, a).Ares_J_mol/(R*(T-dt))
    s = state(T, q.P_Pa, a)
    hfd = R*T*(-T*(atp-atm)/(2dt)+q.Z-1.0)
    @test isapprox(s.Hres_J_mol, hfd; rtol=2e-7, atol=1e-5)
    reverse_a = inputs([2, 1], [0.6, 0.4], 0.03)
    z = state(T, q.P_Pa, reverse_a)
    @test isapprox(z.rho_mol_m3, s.rho_mol_m3; rtol=1e-10)
    @test isapprox(reverse(z.lnphi), s.lnphi; rtol=1e-9, atol=1e-11)
    zero_state = pressure(T, 0.0, a)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    @test_throws ArgumentError state(-1.0, 1e5, a)
    @test_throws ArgumentError state(300.0, 0.0, a)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.2, 0.2],
        a.m, a.s, a.e, a.K)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, a.x,
        a.m, a.s, a.e, [0.0 0.03; 0.04 0.0])
end

const BUBBLES = [
    (1, 2, 110.0, 0.20, 0.03, 472579.46698263625, 0.8243041722003566,
     26193.127074656597, 566.9511016425299),
    (1, 2, 110.0, 0.50, 0.03, 852398.2826599112, 0.9179732310657825,
     25429.619792173275, 1104.2535359385286),
    (1, 2, 110.0, 0.80, 0.03, 1181814.649573612, 0.9631577839247548,
     23920.71290166181, 1657.1571345689167),
    (2, 3, 230.0, 0.20, 0.00, 1896717.7223157017, 0.9344545956945454,
     14056.40663214564, 1111.4098042329963),
    (2, 3, 230.0, 0.50, 0.00, 4772200.340716228, 0.9575369907804114,
     15309.891320543467, 3442.9827935899625),
    (2, 3, 230.0, 0.65, 0.00, 6287002.442730186, 0.9527438055981285,
     15545.320036513773, 5413.734386659328),
    (3, 4, 320.0, 0.20, 0.00, 303604.0263022044, 0.8587860522549415,
     7852.118129114919, 120.03412025846812),
    (3, 4, 320.0, 0.50, 0.00, 730617.8159013254, 0.956006051786532,
     8788.39269658902, 307.0783460380258),
    (3, 4, 320.0, 0.80, 0.00, 1219911.885996888, 0.9865035641696666,
     9816.185787641556, 557.6382807353906)
]

@testset "Public bubble points" begin
    for (i, j, T, x1, k, P, y1, rl, rv) in BUBBLES
        a = inputs([i, j], [x1, 1.0-x1], k)
        b = bubble_point(T, a.x, a.m, a.s, a.e, a.mass, a.K)
        @test b.converged
        @test abs(b.P_Pa-P) <= 0.005*P+1000.0
        @test abs(b.y_vapor[1]-y1) <= 0.001
        @test abs(sum(b.y_vapor)-1.0) < 1e-12
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
        @test abs(b.rho_liquid_mol_m3-rl) <= 0.005*rl+0.1
        @test abs(b.rho_vapor_mol_m3-rv) <= 0.005*rv+0.1
        if b.converged
            l = state(T, b.P_Pa, a; phase="liquid")
            av = inputs([i, j], b.y_vapor, k)
            v = state(T, b.P_Pa, av; phase="vapor")
            @test l.converged && v.converged
            residual = log.(a.x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
            @test maximum(abs, residual) < 2e-6
        end
    end
end

@testset "Pure saturation and binary endpoints" begin
    a = inputs([2], [1.0])
    b = bubble_point(110.0, a.x, a.m, a.s, a.e, a.mass, a.K)
    @test b.converged
    if b.converged
        l = state(110.0, b.P_Pa, a; phase="liquid")
        v = state(110.0, b.P_Pa, a; phase="vapor")
        @test l.rho_mol_m3 > v.rho_mol_m3
        @test abs(l.lnphi[1]-v.lnphi[1]) < 1e-7
    end
    endpoint = inputs([1, 2], [0.0, 1.0], 0.03)
    be = bubble_point(110.0, endpoint.x, endpoint.m, endpoint.s,
                      endpoint.e, endpoint.mass, endpoint.K)
    @test be.converged
    @test be.y_vapor == [0.0, 1.0]
    if b.converged && be.converged
        @test isapprox(b.P_Pa, be.P_Pa; rtol=1e-10)
    end
end