using Test
using GrossPCSAFT

const MS = [1.2414, 1.0, 2.0020, 3.0576]
const SS = [3.2992, 3.7039, 3.6184, 3.7983]
const ES = [89.223, 150.03, 208.11, 236.77]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

function parameters(ids, k=0.0)
    ii = collect(ids)
    K = zeros(length(ii), length(ii))
    if length(ii) == 2
        K[1, 2] = K[2, 1] = k
    end
    return MS[ii], SS[ii], ES[ii], MW[ii], K
end

# Rows are T, P, x, component indices, kij, rho, Z, Ares, Hres, Sres.
const PUBLIC_STATES = [
    (298.15, 1e6, [1.0], (1,), 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, [1.0], (1,), 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, [1.0], (2,), 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, [1.0], (2,), 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, [1.0], (3,), 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, [1.0], (3,), 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, [1.0], (4,), 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, [1.0], (4,), 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, [0.5, 0.5], (1,2), 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, [0.25, 0.75], (1,2), 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, [0.5, 0.5], (1,2), 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, [0.75, 0.25], (1,2), 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, [0.5, 0.5], (2,3), 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, [0.25, 0.75], (2,3), 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, [0.5, 0.5], (2,3), 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, [0.75, 0.25], (2,3), 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, [0.5, 0.5], (3,4), 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, [0.25, 0.75], (3,4), 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, [0.5, 0.5], (3,4), 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, [0.75, 0.25], (3,4), 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
]

@testset "Public homogeneous states" begin
    for row in PUBLIC_STATES
        T, P, x, ids, k, rho, Z, A, H, S = row
        m, s, e, mass, K = parameters(ids, k)
        out = evaluate_state(T, P, x, m, s, e, mass, K, "stable")
        @test out.converged
        if out.converged
            @test isapprox(out.rho_mol_m3, rho; rtol=2e-4, atol=0.02)
            @test isapprox(out.Z, Z; rtol=2e-4, atol=0.00006)
            @test isapprox(out.Ares_J_mol, A; rtol=5e-4, atol=0.03)
            @test isapprox(out.Hres_J_mol, H; rtol=2e-3, atol=0.2)
            @test isapprox(out.Sres_J_mol_K, S; rtol=3e-3, atol=0.01)
            recovered = evaluate_pressure(T, out.rho_mol_m3, x, m, s, e, K)
            @test isapprox(recovered.P_Pa, P; rtol=1e-9, atol=1e-5)
            @test isapprox(out.Gres_J_mol, R*T*sum(x .* out.lnphi);
                           rtol=1e-10, atol=1e-8)
            @test isapprox(out.Hres_J_mol - T*out.Sres_TP_J_mol_K,
                           out.Gres_J_mol; rtol=1e-10, atol=1e-8)
        end
    end
end

const PUBLIC_PHI = [
    (9, [0.99638409300051378, 0.96594491322778897]),
    (10, [1.0085434844332986, 0.86816902826881492]),
    (11, [0.99261692620723663, 0.87639600879985691]),
    (12, [0.98428009751892209, 0.8886797414182882]),
    (13, [1.0040696264200901, 0.90671171562744468]),
    (14, [1.137034581456116, 0.63532219578890803]),
]

@testset "Public fugacity coefficients" begin
    for (index, phi) in PUBLIC_PHI
        T, P, x, ids, k = PUBLIC_STATES[index][1:5]
        m, s, e, mass, K = parameters(ids, k)
        out = evaluate_state(T, P, x, m, s, e, mass, K, "stable")
        @test out.converged
        if out.converged
            for i in 1:2
                @test isapprox(exp(out.lnphi[i]), phi[i]; rtol=0.001, atol=1e-5)
            end
        end
    end
end

# T, components, kij, x1, P, y1, rho_liquid, rho_vapor
const PUBLIC_BUBBLES = [
    (110.0, (1,2), 0.03, 0.2, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
    (110.0, (1,2), 0.03, 0.5, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    (110.0, (1,2), 0.03, 0.8, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    (230.0, (2,3), 0.0, 0.2, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    (230.0, (2,3), 0.0, 0.5, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    (230.0, (2,3), 0.0, 0.65, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
    (320.0, (3,4), 0.0, 0.2, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
    (320.0, (3,4), 0.0, 0.5, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
    (320.0, (3,4), 0.0, 0.8, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906),
]

@testset "Public bubble points" begin
    for (T, ids, k, x1, P, y1, rl, rv) in PUBLIC_BUBBLES
        m, s, e, mass, K = parameters(ids, k)
        out = bubble_point(T, [x1, 1-x1], m, s, e, mass, K)
        @test out.converged
        if out.converged
            @test abs(out.P_Pa - P) <= 0.005*P + 1000
            @test abs(out.y_vapor[1] - y1) <= 0.001
            @test abs(out.rho_liquid_mol_m3 - rl) <= 0.005*rl + 0.1
            @test abs(out.rho_vapor_mol_m3 - rv) <= 0.005*rv + 0.1
            @test isapprox(sum(out.y_vapor), 1.0; atol=1e-14)
            @test out.rho_liquid_mol_m3 > out.rho_vapor_mol_m3 > 0
            @test maximum(abs, out.log_fugacity_residual) < 1e-7
        end
    end
end

@testset "Limits, identities, and invalid inputs" begin
    m, s, e, mass, K = parameters((1,2), 0.03)
    x = [0.4, 0.6]
    vacuum = evaluate_pressure(300.0, 0.0, x, m, s, e, K)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0

    rho, dr, T = 1000.0, 0.01, 300.0
    center = evaluate_pressure(T, rho, x, m, s, e, K)
    plus = evaluate_pressure(T, rho+dr, x, m, s, e, K)
    minus = evaluate_pressure(T, rho-dr, x, m, s, e, K)
    Zderivative = 1 + rho/(R*T) *
        (plus.Ares_J_mol-minus.Ares_J_mol)/(2*dr)
    @test isapprox(center.Z, Zderivative; rtol=1e-7, atol=1e-9)

    perm = [2,1]
    reversed = evaluate_pressure(T, rho, x[perm], m[perm], s[perm],
                                 e[perm], K[perm,perm])
    @test isapprox(center.Z, reversed.Z; rtol=1e-13)
    @test isapprox(center.Ares_J_mol, reversed.Ares_J_mol; rtol=1e-13)

    @test_throws ArgumentError evaluate_pressure(0.0, rho, x, m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(T, -1.0, x, m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.2,0.2], m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(T, rho, [-0.1,1.1], m, s, e, K)
    @test_throws DimensionMismatch evaluate_pressure(T, rho, x, [1.0], s, e, K)
    @test_throws ArgumentError evaluate_pressure(
        T, rho, x, m, s, e, [0.0 0.03; 0.01 0.0])
    @test_throws ArgumentError evaluate_state(
        T, -1.0, x, m, s, e, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        T, 1e5, x, m, s, e, mass, K, "unknown")
end