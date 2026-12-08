using Test
using TitanPCSAFT

const PARAMS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function inputs(indices, x, k=0.0)
    m = [PARAMS[i].m for i in indices]
    s = [PARAMS[i].sigma for i in indices]
    e = [PARAMS[i].epsilon for i in indices]
    M = [PARAMS[i].mass for i in indices]
    K = zeros(length(indices), length(indices))
    if length(indices) == 2
        K[1, 2] = K[2, 1] = k
    end
    (x, m, s, e, M, K)
end

@testset "Input validation and zero-density limit" begin
    x, m, s, e, M, K = inputs([1, 2], [0.5, 0.5], 0.03)
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, x, m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.2, 0.2], m, s, e, K)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, s, e, M, K, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, s, e, M, K, "unknown")
    @test_throws DimensionMismatch evaluate_pressure(300.0, 100.0, x, [1.0], s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, m, s, e, [0.0 0.1; 0.2 0.0])
    z = evaluate_pressure(300.0, 0.0, x, m, s, e, K)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
end

# Supplied EgiChem rows are validation data only.
# Columns: component indices, T, P, x1, kij, density, Z, Ares, Hres, Sres(T,rho).
const PUBLIC_STATES = [
    (1, 0, 298.15, 1e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2e6, 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8e6, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8e6, 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8e6, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2e6, 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8e6, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8e6, 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Twenty supplied density and caloric references" begin
    for row in PUBLIC_STATES
        i, j, T, P, x1, k, rho, Z, A, H, S = row
        indices = j == 0 ? [i] : [i, j]
        composition = j == 0 ? [1.0] : [x1, 1.0 - x1]
        x, m, s, e, M, K = inputs(indices, composition, k)
        q = evaluate_state(T, P, x, m, s, e, M, K, "stable")
        @test q.converged
        @test isapprox(q.rho_mol_m3, rho; rtol=5e-5, atol=0.02)
        @test isapprox(q.Z, Z; rtol=1e-4, atol=6e-5)
        @test isapprox(q.Ares_J_mol, A; rtol=5e-4, atol=0.03)
        @test isapprox(q.Hres_J_mol, H; rtol=2e-3, atol=0.10)
        @test isapprox(q.Sres_J_mol_K, S; rtol=3e-3, atol=0.003)
        fixed = evaluate_pressure(T, q.rho_mol_m3, x, m, s, e, K)
        @test isapprox(fixed.P_Pa, P; rtol=1e-8, atol=1e-5)
    end
end

const PHI_REFERENCES = [
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803)
]

@testset "Fugacity and thermodynamic identities" begin
    for (index, phi1, phi2) in PHI_REFERENCES
        row = PUBLIC_STATES[index]
        i, j, T, P, x1, k = row[1:6]
        x, m, s, e, M, K = inputs([i, j], [x1, 1.0 - x1], k)
        q = evaluate_state(T, P, x, m, s, e, M, K, "stable")
        @test isapprox(q.phi[1], phi1; rtol=0.001, atol=1e-5)
        @test isapprox(q.phi[2], phi2; rtol=0.001, atol=1e-5)
        @test isapprox(sum(x .* q.lnphi), q.Gres_J_mol / (R * T); atol=1e-11)
        @test isapprox(q.Hres_J_mol - T * q.Sres_PT_J_mol_K,
            q.Gres_J_mol; atol=1e-8)
    end

    x, m, s, e, M, K = inputs([1, 2], [0.3, 0.7], 0.03)
    T, rho = 298.15, 2500.0
    q = evaluate_pressure(T, rho, x, m, s, e, K)
    h = rho * 1e-5
    ap = evaluate_pressure(T, rho + h, x, m, s, e, K).Ares_J_mol
    am = evaluate_pressure(T, rho - h, x, m, s, e, K).Ares_J_mol
    @test isapprox(q.P_Pa, rho * R * T + rho^2 * (ap - am) / (2h); rtol=1e-7)

    state = evaluate_state(T, q.P_Pa, x, m, s, e, M, K, "stable")
    dt = T * 1e-5
    atp = evaluate_pressure(T + dt, rho, x, m, s, e, K).Ares_J_mol
    atm = evaluate_pressure(T - dt, rho, x, m, s, e, K).Ares_J_mol
    dAdT = (atp - atm) / (2dt)
    @test isapprox(state.Sres_J_mol_K, -dAdT; rtol=1e-6)
    @test isapprox(state.Hres_J_mol,
        q.Ares_J_mol - T * dAdT + R * T * (q.Z - 1.0); rtol=1e-6)

    rev = [2, 1]
    other = evaluate_state(T, q.P_Pa, x[rev], m[rev], s[rev], e[rev],
        M[rev], K[rev, rev], "stable")
    @test isapprox(other.rho_mol_m3, state.rho_mol_m3; rtol=1e-11)
    @test isapprox(other.lnphi[rev], state.lnphi; rtol=1e-10, atol=1e-11)

    pure = evaluate_pressure(300.0, 1000.0, [1.0], [1.7], [3.5], [180.0], zeros(1, 1))
    split = evaluate_pressure(300.0, 1000.0, [0.2, 0.8], [1.7, 1.7],
        [3.5, 3.5], [180.0, 180.0], zeros(2, 2))
    @test isapprox(pure.Z, split.Z; atol=1e-12)
    @test isapprox(pure.Ares_J_mol, split.Ares_J_mol; atol=1e-10)
end

const BUBBLE_REFERENCES = [
    (1, 2, 110.0, 0.20, 0.03, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
    (1, 2, 110.0, 0.50, 0.03, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    (1, 2, 110.0, 0.80, 0.03, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    (2, 3, 230.0, 0.20, 0.0, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    (2, 3, 230.0, 0.50, 0.0, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    (2, 3, 230.0, 0.65, 0.0, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
    (3, 4, 320.0, 0.20, 0.0, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
    (3, 4, 320.0, 0.50, 0.0, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
    (3, 4, 320.0, 0.80, 0.0, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906)
]

@testset "Nine supplied binary bubble references" begin
    for row in BUBBLE_REFERENCES
        i, j, T, x1, k, P, y1, rhoL, rhoV = row
        x, m, s, e, M, K = inputs([i, j], [x1, 1.0 - x1], k)
        b = bubble_point(T, x, m, s, e, M, K)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test abs(b.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
            @test abs(b.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
            @test sum(b.y_vapor) ≈ 1.0
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
            L = evaluate_state(T, b.P_Pa, x, m, s, e, M, K, "liquid")
            V = evaluate_state(T, b.P_Pa, b.y_vapor, m, s, e, M, K, "vapor")
            @test maximum(abs.(log.(x) .+ L.lnphi .-
                log.(b.y_vapor) .- V.lnphi)) < 1e-6
        end
    end
end