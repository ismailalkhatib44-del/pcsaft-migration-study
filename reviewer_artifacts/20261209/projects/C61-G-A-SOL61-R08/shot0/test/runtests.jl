using Test
using PCSAFT

# These fixtures are validation data only. They are never loaded by the EOS.
const PARAMS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(ids, k=0.0)
    ps = [PARAMS[i] for i in ids]
    n = length(ps)
    kk = zeros(n, n)
    if n == 2
        kk[1, 2] = kk[2, 1] = k
    end
    return ([p.m for p in ps], [p.sigma for p in ps],
            [p.epsilon for p in ps], [p.mass for p in ps], kk)
end

@testset "Inputs and dilute limit" begin
    m, s, e, mass, k = parameters([2])
    z = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, k)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.9], m, s, e, k)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, s, e, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m, s, e, mass, k, "unknown")
    m2, s2, e2, mass2, k2 = parameters([1, 2], 0.03)
    bad = copy(k2)
    bad[1, 2] = 0.05
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5], m2, s2, e2, bad)
end

# id1, id2 (zero means pure), T[K], P[Pa], x1, kij,
# density[mol/m3], Z, A[J/mol], H[J/mol], S(T,rho)[J/(mol K)].
const PUBLIC_STATES = [
    (1, 0, 298.15, 1e6, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1e7, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1e6, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1e7, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1e6, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1e7, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1e6, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1e7, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Twenty public homogeneous states" begin
    for row in PUBLIC_STATES
        i, j, T, P, x1, kij, rho, Z, A, H, S = row
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        m, s, e, mass, k = parameters(ids, kij)
        state = evaluate_state(T, P, x, m, s, e, mass, k, "stable")
        @test state.converged
        if state.converged
            @test isapprox(state.rho_mol_m3, rho; rtol=5e-4, atol=0.03)
            @test isapprox(state.Z, Z; rtol=5e-4, atol=1e-4)
            @test isapprox(state.Ares_J_mol, A; rtol=5e-4, atol=0.05)
            @test isapprox(state.Hres_J_mol, H; rtol=5e-4, atol=0.2)
            @test isapprox(state.Sres_J_mol_K, S; rtol=5e-4, atol=0.002)
            pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, s, e, k)
            @test pressure.converged
            @test isapprox(pressure.P_Pa, P; rtol=2e-8, atol=1e-5)
            @test isapprox(state.Gres_PT_J_mol,
                           state.Hres_J_mol - T * state.Sres_PT_J_mol_K;
                           rtol=2e-12, atol=1e-8)
            @test isapprox(sum(x .* state.lnphi),
                           state.Gres_PT_J_mol / (PCSAFT.R * T);
                           rtol=2e-12, atol=1e-11)
        end
    end
end

@testset "Independent thermodynamic derivative checks" begin
    m, s, e, mass, k = parameters([1, 2], 0.03)
    x = [0.4, 0.6]
    T = 300.0
    rho = 3000.0
    h = 0.03
    at = evaluate_pressure(T, rho, x, m, s, e, k)
    plus = evaluate_pressure(T, rho + h, x, m, s, e, k)
    minus = evaluate_pressure(T, rho - h, x, m, s, e, k)
    @test isapprox((plus.P_Pa - minus.P_Pa) / (2h),
                   at.dP_drho_Pa_m3_mol; rtol=1e-7)
    da_drho = (plus.Ares_J_mol - minus.Ares_J_mol) / (2h)
    @test isapprox(at.Z - 1.0, rho * da_drho / (PCSAFT.R * T);
                   rtol=1e-7)
    state = evaluate_state(T, at.P_Pa, x, m, s, e, mass, k, "vapor")
    @test state.converged
    if state.converged
        rr = state.rho_mol_m3
        ht = 0.003
        ap = evaluate_pressure(T + ht, rr, x, m, s, e, k).Ares_J_mol
        am = evaluate_pressure(T - ht, rr, x, m, s, e, k).Ares_J_mol
        @test isapprox(-(ap - am) / (2ht), state.Sres_J_mol_K;
                       rtol=1e-7, atol=1e-7)
    end
end

const FUGACITY_REFERENCES = [
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803)
]

@testset "Public fugacities" begin
    for (index, phi1, phi2) in FUGACITY_REFERENCES
        row = PUBLIC_STATES[index]
        i, j, T, P, x1, kij = row[1:6]
        m, s, e, mass, k = parameters([i, j], kij)
        state = evaluate_state(T, P, [x1, 1 - x1], m, s, e, mass, k, "stable")
        @test state.converged
        if state.converged
            @test isapprox(state.phi[1], phi1; rtol=0.001, atol=1e-5)
            @test isapprox(state.phi[2], phi2; rtol=0.001, atol=1e-5)
        end
    end
end

# T, component indices, x1, kij, P, y1, liquid density, vapor density.
const BUBBLE_REFERENCES = [
    (110.0, 1, 2, 0.20, 0.03, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
    (110.0, 1, 2, 0.50, 0.03, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    (110.0, 1, 2, 0.80, 0.03, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    (230.0, 2, 3, 0.20, 0.00, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    (230.0, 2, 3, 0.50, 0.00, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    (230.0, 2, 3, 0.65, 0.00, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
    (320.0, 3, 4, 0.20, 0.00, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
    (320.0, 3, 4, 0.50, 0.00, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
    (320.0, 3, 4, 0.80, 0.00, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906)
]

@testset "Nine public binary bubble points" begin
    for row in BUBBLE_REFERENCES
        T, i, j, x1, kij, P, y1, rhoL, rhoV = row
        m, s, e, mass, k = parameters([i, j], kij)
        x = [x1, 1.0 - x1]
        result = bubble_point(T, x, m, s, e, mass, k)
        @test result.converged
        if result.converged
            @test abs(result.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(result.y_vapor[1] - y1) <= 0.001
            @test abs(result.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
            @test abs(result.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
            @test isapprox(sum(result.y_vapor), 1.0; atol=1e-14)
            @test result.rho_liquid_mol_m3 > result.rho_vapor_mol_m3 > 0.0
            L = evaluate_pressure(T, result.rho_liquid_mol_m3, x, m, s, e, k)
            V = evaluate_pressure(T, result.rho_vapor_mol_m3,
                                  result.y_vapor, m, s, e, k)
            @test isapprox(L.P_Pa, result.P_Pa; rtol=2e-8, atol=1e-5)
            @test isapprox(V.P_Pa, result.P_Pa; rtol=2e-8, atol=1e-5)
            residual = log.(x) .+ result.lnphi_liquid .-
                       log.(result.y_vapor) .- result.lnphi_vapor
            @test maximum(abs.(residual)) < 1e-8
        end
    end
end

@testset "Component permutation and explicit parameters" begin
    m, s, e, mass, k = parameters([1, 2], 0.03)
    x = [0.3, 0.7]
    a = evaluate_state(310.0, 4e6, x, m, s, e, mass, k, "stable")
    permutation = [2, 1]
    b = evaluate_state(310.0, 4e6, x[permutation], m[permutation],
                       s[permutation], e[permutation], mass[permutation],
                       k[permutation, permutation], "stable")
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-10)
        @test isapprox(a.lnphi, b.lnphi[permutation]; rtol=1e-9, atol=1e-11)
    end
    arbitrary = evaluate_pressure(410.0, 2300.0, [0.37, 0.63],
                                  [1.17, 2.43], [3.41, 3.87],
                                  [126.7, 219.4], [0.0 -0.014; -0.014 0.0])
    @test arbitrary.converged
    @test isfinite(arbitrary.P_Pa)
end