using Test
using PCSAFT

const PARAMS = (
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0, 3.7039, 150.030, 16.0425),
    (2.0020, 3.6184, 208.110, 44.0956),
    (3.0576, 3.7983, 236.770, 86.1754)
)

function parameters(indices, interaction=0.0)
    m = [PARAMS[i][1] for i in indices]
    s = [PARAMS[i][2] for i in indices]
    e = [PARAMS[i][3] for i in indices]
    M = [PARAMS[i][4] for i in indices]
    k = zeros(length(indices), length(indices))
    if length(indices) == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return m, s, e, M, k
end

# (temperature K, pressure Pa, first fraction, component indices, kij,
#  density, Z, Ares, Hres, residual entropy at the same T and density)
const PUBLIC_STATES = (
    (298.15, 1e6, 1.0, (1,), 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, 1.0, (1,), 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, 1.0, (2,), 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, 1.0, (2,), 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, 1.0, (3,), 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, 1.0, (3,), 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, 1.0, (4,), 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, 1.0, (4,), 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, 0.5, (1,2), 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, 0.25, (1,2), 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, 0.5, (1,2), 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, 0.75, (1,2), 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, 0.5, (2,3), 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, 0.25, (2,3), 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, 0.5, (2,3), 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, 0.75, (2,3), 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, 0.5, (3,4), 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, 0.25, (3,4), 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, 0.5, (3,4), 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, 0.75, (3,4), 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
)

@testset "Disclosed homogeneous states" begin
    for row in PUBLIC_STATES
        T, P, x1, indices, interaction, rho, Z, A, H, S = row
        m, s, e, M, k = parameters(indices, interaction)
        x = length(indices) == 1 ? [1.0] : [x1, 1.0 - x1]
        q = evaluate_state(T, P, x, m, s, e, M, k, "stable")
        @test q.converged
        if q.converged
            @test isapprox(q.rho_mol_m3, rho; rtol=0.001, atol=0.1)
            @test isapprox(q.Z, Z; rtol=0.001, atol=0.0001)
            @test isapprox(q.Ares_J_mol, A; rtol=0.002, atol=0.05)
            @test isapprox(q.Hres_J_mol, H; rtol=0.002, atol=0.3)
            @test isapprox(q.Sres_J_mol_K, S; rtol=0.002, atol=0.002)
            @test abs(q.pressure_residual) < 1e-8
        end
    end
end

const PHI_REFERENCES = (
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.88867974141828820),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.1370345814561160, 0.63532219578890803)
)

@testset "Disclosed fugacities" begin
    for (index, p1, p2) in PHI_REFERENCES
        T, P, x1, indices, interaction = PUBLIC_STATES[index][1:5]
        m, s, e, M, k = parameters(indices, interaction)
        q = evaluate_state(T, P, [x1, 1-x1], m, s, e, M, k, "stable")
        @test q.converged
        @test isapprox(q.phi[1], p1; rtol=0.001, atol=1e-5)
        @test isapprox(q.phi[2], p2; rtol=0.001, atol=1e-5)
    end
end

const BUBBLE_REFERENCES = (
    (110.0, (1,2), 0.03, 0.2, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
    (110.0, (1,2), 0.03, 0.5, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    (110.0, (1,2), 0.03, 0.8, 1181814.649573612, 0.9631577839247548, 23920.712901661810, 1657.1571345689167),
    (230.0, (2,3), 0.0, 0.2, 1896717.7223157017, 0.9344545956945454, 14056.406632145640, 1111.4098042329963),
    (230.0, (2,3), 0.0, 0.5, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    (230.0, (2,3), 0.0, 0.65, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
    (320.0, (3,4), 0.0, 0.2, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
    (320.0, (3,4), 0.0, 0.5, 730617.8159013254, 0.9560060517865320, 8788.392696589020, 307.0783460380258),
    (320.0, (3,4), 0.0, 0.8, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906)
)

@testset "Disclosed binary bubbles" begin
    for row in BUBBLE_REFERENCES
        T, indices, interaction, x1, P, y1, rl, rv = row
        m, s, e, M, k = parameters(indices, interaction)
        q = bubble_point(T, [x1, 1-x1], m, s, e, M, k)
        @test q.converged
        if q.converged
            @test isapprox(q.P_Pa, P; rtol=0.005, atol=1000.0)
            @test abs(q.y_vapor[1] - y1) <= 0.001
            @test abs(sum(q.y_vapor) - 1.0) <= 1e-14
            @test isapprox(q.rho_liquid_mol_m3, rl; rtol=0.005, atol=0.1)
            @test isapprox(q.rho_vapor_mol_m3, rv; rtol=0.005, atol=0.1)
            @test q.rho_liquid_mol_m3 > q.rho_vapor_mol_m3 > 0.0
            @test q.fugacity_residual < 1e-7
        end
    end
end

@testset "Thermodynamic identities and ordering" begin
    m, s, e, M, k = parameters((1,2), 0.03)
    T, P, x = 298.15, 8e6, [0.37, 0.63]
    q = evaluate_state(T, P, x, m, s, e, M, k, "stable")
    @test q.converged
    rho = q.rho_mol_m3
    dr = rho * 1e-5
    ap = evaluate_pressure(T, rho + dr, x, m, s, e, k)
    am = evaluate_pressure(T, rho - dr, x, m, s, e, k)
    da = (ap.Ares_J_mol - am.Ares_J_mol) / (2dr)
    @test isapprox(rho * da / (R*T), q.Z - 1; rtol=1e-6, atol=1e-8)
    dt = T * 1e-5
    atp = evaluate_pressure(T + dt, rho, x, m, s, e, k)
    atm = evaluate_pressure(T - dt, rho, x, m, s, e, k)
    entropy = -(atp.Ares_J_mol - atm.Ares_J_mol) / (2dt)
    @test isapprox(entropy, q.Sres_J_mol_K; rtol=1e-6, atol=1e-7)
    @test isapprox(
        q.Ares_J_mol + T*q.Sres_J_mol_K + R*T*(q.Z-1),
        q.Hres_J_mol; rtol=1e-12, atol=1e-8
    )
    @test isapprox(
        q.Hres_J_mol - T*q.Sres_TP_J_mol_K,
        q.Gres_J_mol; rtol=1e-12, atol=1e-8
    )
    @test isapprox(
        R*T*sum(x .* q.lnphi), q.Gres_J_mol; rtol=1e-11, atol=1e-8
    )
    rev = [2,1]
    qr = evaluate_state(T, P, x[rev], m[rev], s[rev], e[rev], M[rev], k[rev,rev], "stable")
    @test isapprox(qr.rho_mol_m3, rho; rtol=1e-10)
    @test all(isapprox.(qr.phi, q.phi[rev]; rtol=1e-10))
    zero = evaluate_pressure(T, 0.0, x, m, s, e, k)
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0
    dilute = evaluate_state(T, 1e-2, x, m, s, e, M, k, "vapor")
    @test dilute.converged
    @test abs(dilute.Z - 1.0) < 1e-7

    m2, s2, e2, M2, k2 = parameters((3,4))
    b = bubble_point(320.0, [0.5,0.5], m2, s2, e2, M2, k2)
    br = bubble_point(
        320.0, [0.5,0.5], m2[rev], s2[rev], e2[rev], M2[rev], k2[rev,rev]
    )
    @test b.converged && br.converged
    if b.converged && br.converged
        @test isapprox(b.P_Pa, br.P_Pa; rtol=1e-7)
        @test abs(b.y_vapor[1] - br.y_vapor[2]) < 1e-7
    end
end

@testset "Input validation" begin
    m, s, e, M, k = parameters((1,2), 0.03)
    @test_throws ArgumentError evaluate_state(0.0, 1e6, [0.5,0.5], m, s, e, M, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [0.5,0.5], m, s, e, M, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e6, [0.5,0.4], m, s, e, M, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e6, [-0.1,1.1], m, s, e, M, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e6, [0.5,0.5], m, s, e, M, [0.0 0.1; 0.0 0.0], "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e6, [0.5,0.5], m, s, e, M, k, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [0.5,0.5], m, s, e, k)
end