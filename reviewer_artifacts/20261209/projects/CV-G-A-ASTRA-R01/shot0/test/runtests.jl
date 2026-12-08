using Test
using PCSAFT

const PARAMS = (
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0000, 3.7039, 150.030, 16.0425),
    (2.0020, 3.6184, 208.110, 44.0956),
    (3.0576, 3.7983, 236.770, 86.1754)
)

function vectors(indices)
    return ([PARAMS[i][1] for i in indices],
            [PARAMS[i][2] for i in indices],
            [PARAMS[i][3] for i in indices],
            [PARAMS[i][4] for i in indices])
end

# Public reference data are used exclusively in tests.
# indices, T, P, x1, kij, rho, Z, Ares, Hres, Sres(T,rho)
const PUBLIC_STATES = (
    ((1,), 298.15, 1e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1,2), 298.15, 2e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1,2), 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1,2), 298.15, 8e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1,2), 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2,3), 423.15, 2e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2,3), 423.15, 8e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2,3), 423.15, 8e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2,3), 423.15, 8e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3,4), 548.15, 2e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3,4), 548.15, 8e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3,4), 548.15, 8e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3,4), 548.15, 8e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
)

@testset "Public homogeneous states" begin
    for row in PUBLIC_STATES
        indices, T, P, x1, k, rho, Z, A, H, S = row
        m, sigma, epsilon, mw = vectors(indices)
        x = length(indices) == 1 ? [1.0] : [x1, 1 - x1]
        kij = length(indices) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
        s = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=0.001, atol=0.02)
        @test isapprox(s.Z, Z; rtol=0.001, atol=0.0001)
        @test isapprox(s.Ares_J_mol, A; rtol=0.003, atol=0.02)
        @test isapprox(s.Hres_J_mol, H; rtol=0.003, atol=0.1)
        @test isapprox(s.Sres_J_mol_K, S; rtol=0.003, atol=0.002)
        back = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test back.converged
        @test isapprox(back.P_Pa, P; rtol=2e-8)
        @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                       s.Gres_J_mol; rtol=1e-11, atol=1e-8)
        @test isapprox(PCSAFT.R * T * sum(x .* s.lnphi),
                       s.Gres_J_mol; rtol=1e-11, atol=1e-8)
    end
end

@testset "Public fugacity" begin
    expected = (
        (9, 0.99638409300051378, 0.96594491322778897),
        (10, 1.0085434844332986, 0.86816902826881492),
        (11, 0.99261692620723663, 0.87639600879985691),
        (12, 0.98428009751892209, 0.8886797414182882),
        (13, 1.0040696264200901, 0.90671171562744468),
        (14, 1.137034581456116, 0.63532219578890803)
    )
    for (index, f1, f2) in expected
        indices, T, P, x1, k = PUBLIC_STATES[index][1:5]
        m, sigma, epsilon, mw = vectors(indices)
        s = evaluate_state(T, P, [x1, 1-x1], m, sigma, epsilon,
                           mw, [0.0 k; k 0.0], "stable")
        @test isapprox(s.phi[1], f1; rtol=0.001, atol=1e-5)
        @test isapprox(s.phi[2], f2; rtol=0.001, atol=1e-5)
    end
end

@testset "Independent thermodynamic identities and limits" begin
    m = [1.27, 2.61]
    sigma = [3.31, 3.89]
    epsilon = [101.7, 227.8]
    mw = [29.0, 71.0]
    x = [0.37, 0.63]
    kij = [0.0 0.021; 0.021 0.0]
    T, rho = 330.0, 1800.0
    e = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    h = rho * 1e-5
    ap = evaluate_pressure(T, rho+h, x, m, sigma, epsilon, kij).Ares_J_mol
    am = evaluate_pressure(T, rho-h, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(e.Z, 1 + rho * (ap-am) / (2*h*PCSAFT.R*T);
                   rtol=1e-8, atol=1e-9)
    s = evaluate_state(T, e.P_Pa, x, m, sigma, epsilon, mw, kij, "vapor")
    dt = T * 1e-4
    plus = evaluate_pressure(T+dt, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    minus = evaluate_pressure(T-dt, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    entropy_fd = -(plus.Ares_J_mol-minus.Ares_J_mol) / (2*dt)
    @test isapprox(s.Sres_J_mol_K, entropy_fd; rtol=1e-6, atol=1e-7)

    z = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test z.converged && z.Z == 1 && z.P_Pa == 0 && z.Ares_J_mol == 0
    dilute = evaluate_state(T, 1.0, x, m, sigma, epsilon, mw, kij, "vapor")
    @test maximum(abs.(dilute.phi .- 1)) < 1e-5

    rev = evaluate_state(T, e.P_Pa, reverse(x), reverse(m), reverse(sigma),
                         reverse(epsilon), reverse(mw), kij[end:-1:1,end:-1:1], "vapor")
    @test isapprox(s.rho_mol_m3, rev.rho_mol_m3; rtol=1e-10)
    @test isapprox(s.lnphi, reverse(rev.lnphi); rtol=1e-9, atol=1e-10)

    @test_throws ArgumentError evaluate_pressure(-T, rho, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.2,0.2], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, sigma, epsilon,
                                                 [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, sigma, epsilon, mw, kij, "stable")
    @test_throws ArgumentError evaluate_state(T, 1e5, x, m, sigma, epsilon, mw, kij, "unknown")
end

const BUBBLES = (
    ((1,2), 110.0, 0.20, 0.03, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
    ((1,2), 110.0, 0.50, 0.03, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    ((1,2), 110.0, 0.80, 0.03, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    ((2,3), 230.0, 0.20, 0.00, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    ((2,3), 230.0, 0.50, 0.00, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    ((2,3), 230.0, 0.65, 0.00, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
    ((3,4), 320.0, 0.20, 0.00, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
    ((3,4), 320.0, 0.50, 0.00, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
    ((3,4), 320.0, 0.80, 0.00, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906)
)

@testset "Public binary bubble points" begin
    for (indices, T, x1, k, P, y1, rL, rV) in BUBBLES
        m, sigma, epsilon, mw = vectors(indices)
        x = [x1, 1-x1]
        kij = [0.0 k; k 0.0]
        b = bubble_point(T, x, m, sigma, epsilon, mw, kij)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa-P) <= 0.005*P + 1000
            @test abs(b.y_vapor[1]-y1) <= 0.001
            @test abs(b.rho_liquid_mol_m3-rL) <= 0.005*rL + 0.1
            @test abs(b.rho_vapor_mol_m3-rV) <= 0.005*rV + 0.1
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
            @test isapprox(sum(b.y_vapor), 1; atol=1e-13)
            l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mw, kij, "liquid")
            v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mw, kij, "vapor")
            @test maximum(abs.(log.(x) .+ l.lnphi .-
                               log.(b.y_vapor) .- v.lnphi)) < 1e-6
        end
    end
end