using Test
using PacketPCSAFT

# Explicit parameters from the supplied development packet.
const PAR = [
    1.2414 3.2992 89.223 28.0134
    1.0000 3.7039 150.030 16.0425
    2.0020 3.6184 208.110 44.0956
    3.0576 3.7983 236.770 86.1754
]

function parameters(ids, k=0.0)
    ix = collect(ids)
    n = length(ix)
    kk = zeros(n, n)
    if n == 2
        kk[1, 2] = kk[2, 1] = k
    end
    return PAR[ix, 1], PAR[ix, 2], PAR[ix, 3], PAR[ix, 4], kk
end

const PUBLIC_EXPECTED = [
    404.64  0.9969   -7.9182     -68.22     -0.1768
    4062.73 0.9929   -50.5755    -608.18    -1.8113
    411.07  0.9813   -46.8815    -163.74    -0.2367
    4815.90 0.8376   -478.8895   -1693.05   -2.7223
    301.06  0.9441   -199.8159   -615.21    -0.5170
    5864.61 0.4847   -2836.5004  -8681.56   -9.5284
    243.31  0.9018   -462.6493   -1444.48   -0.9745
    4475.52 0.4903   -5208.2323  -17111.90  -17.4778
    822.09  0.9814   -47.8709    -216.35    -0.4103
    3561.67 0.9061   -269.2326   -1067.81   -1.8976
    3431.49 0.9405   -177.2957   -837.18    -1.7182
    3333.73 0.9680   -103.8937   -651.16    -1.5698
    596.37  0.9532   -169.1060   -580.44    -0.5830
    3259.66 0.6976   -1287.0971  -4100.81   -4.1349
    2751.76 0.8263   -706.2933   -2441.60   -2.6569
    2483.84 0.9155   -339.8320   -1374.14   -1.7414
    491.64  0.8926   -512.7661   -1676.75   -1.2304
    3525.82 0.4978   -3623.4371  -11748.81  -10.6481
    2820.63 0.6223   -2363.0848  -7785.79   -6.7525
    2363.49 0.7427   -1472.5881  -5068.77   -4.4211
]

const PUBLIC_INPUTS = [
    (298.15, 10.0,  (1,),   1.00, 0.00),
    (298.15, 100.0, (1,),   1.00, 0.00),
    (298.15, 10.0,  (2,),   1.00, 0.00),
    (298.15, 100.0, (2,),   1.00, 0.00),
    (423.15, 10.0,  (3,),   1.00, 0.00),
    (423.15, 100.0, (3,),   1.00, 0.00),
    (548.15, 10.0,  (4,),   1.00, 0.00),
    (548.15, 100.0, (4,),   1.00, 0.00),
    (298.15, 20.0,  (1, 2), 0.50, 0.03),
    (298.15, 80.0,  (1, 2), 0.25, 0.03),
    (298.15, 80.0,  (1, 2), 0.50, 0.03),
    (298.15, 80.0,  (1, 2), 0.75, 0.03),
    (423.15, 20.0,  (2, 3), 0.50, 0.00),
    (423.15, 80.0,  (2, 3), 0.25, 0.00),
    (423.15, 80.0,  (2, 3), 0.50, 0.00),
    (423.15, 80.0,  (2, 3), 0.75, 0.00),
    (548.15, 20.0,  (3, 4), 0.50, 0.00),
    (548.15, 80.0,  (3, 4), 0.25, 0.00),
    (548.15, 80.0,  (3, 4), 0.50, 0.00),
    (548.15, 80.0,  (3, 4), 0.75, 0.00)
]

@testset "Public density, Z, and caloric states" begin
    for (i, input) in enumerate(PUBLIC_INPUTS)
        T, bar, ids, x1, k = input
        m, s, e, mw, kk = parameters(ids, k)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        P = bar * 1.0e5
        r = evaluate_state(T, P, x, m, s, e, mw, kk, "stable")
        @test r.converged
        if r.converged
            expected = PUBLIC_EXPECTED[i, :]
            @test isapprox(r.rho_mol_m3, expected[1]; rtol=2.0e-4, atol=0.02)
            @test isapprox(r.Z, expected[2]; rtol=1.0e-4, atol=6.0e-5)
            @test isapprox(r.Ares_J_mol, expected[3]; rtol=3.0e-4, atol=0.04)
            @test isapprox(r.Hres_J_mol, expected[4]; rtol=3.0e-4, atol=0.10)
            @test isapprox(r.Sres_J_mol_K, expected[5]; rtol=2.0e-3, atol=0.003)
            @test isapprox(P, r.rho_mol_m3 * R * T * r.Z; rtol=1.0e-8)
            @test isapprox(sum(x .* r.lnphi), r.Gres_J_mol / (R * T);
                           rtol=1.0e-10, atol=1.0e-11)
            @test isapprox(r.Hres_J_mol - T * r.Sres_TP_J_mol_K,
                           r.Gres_J_mol; rtol=1.0e-10, atol=1.0e-8)
        end
    end
end

@testset "Disclosed fugacity references" begin
    refs = [
        0.99638409300051378 0.96594491322778897
        1.0085434844332986  0.86816902826881492
        0.99261692620723663 0.87639600879985691
        0.98428009751892209 0.8886797414182882
        1.0040696264200901  0.90671171562744468
        1.137034581456116   0.63532219578890803
    ]
    for (j, i) in enumerate(9:14)
        T, bar, ids, x1, k = PUBLIC_INPUTS[i]
        m, s, e, mw, kk = parameters(ids, k)
        r = evaluate_state(T, bar * 1.0e5, [x1, 1.0 - x1],
                           m, s, e, mw, kk, "stable")
        @test r.converged
        @test all(isapprox.(r.phi, refs[j, :]; rtol=0.001, atol=1.0e-5))
    end
end

@testset "Thermodynamic differentiation and invariance" begin
    m, s, e, mw, kk = parameters((1, 2), 0.03)
    T, rho, x = 298.15, 3500.0, [0.25, 0.75]
    r = evaluate_pressure(T, rho, x, m, s, e, kk)
    h = rho * 1.0e-5
    ap = evaluate_pressure(T, rho + h, x, m, s, e, kk).Ares_J_mol
    am = evaluate_pressure(T, rho - h, x, m, s, e, kk).Ares_J_mol
    @test isapprox(r.Z - 1.0, rho * (ap - am) / (2.0 * h * R * T);
                   rtol=1.0e-6, atol=1.0e-9)

    st = evaluate_state(T, r.P_Pa, x, m, s, e, mw, kk, "stable")
    dt = T * 1.0e-5
    atp = evaluate_pressure(T + dt, rho, x, m, s, e, kk).Ares_J_mol / (R * (T + dt))
    atm = evaluate_pressure(T - dt, rho, x, m, s, e, kk).Ares_J_mol / (R * (T - dt))
    at = (atp - atm) / (2.0 * dt)
    @test isapprox(st.Hres_J_mol, R * T * (-T * at + r.Z - 1.0);
                   rtol=1.0e-6, atol=1.0e-5)

    permuted = evaluate_state(T, r.P_Pa, reverse(x), reverse(m), reverse(s),
                              reverse(e), reverse(mw), kk[[2, 1], [2, 1]], "stable")
    @test isapprox(st.rho_mol_m3, permuted.rho_mol_m3; rtol=1.0e-10)
    @test all(isapprox.(st.lnphi, reverse(permuted.lnphi);
                       rtol=1.0e-9, atol=1.0e-10))

    z = evaluate_pressure(T, 0.0, x, m, s, e, kk)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0

    # Exact hard-sphere limit: m = 1 and epsilon = 0.
    hs = evaluate_pressure(300.0, 10000.0, [1.0], [1.0], [3.5], [0.0], zeros(1, 1))
    eta = hs.eta
    @test isapprox(hs.Z, (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3;
                   rtol=1.0e-12)

    mixture_endpoint = evaluate_state(T, 1.0e6, [1.0, 0.0],
                                      m, s, e, mw, kk, "stable")
    pure = evaluate_state(T, 1.0e6, [1.0], m[1:1], s[1:1], e[1:1],
                          mw[1:1], zeros(1, 1), "stable")
    @test mixture_endpoint.converged && pure.converged
    @test isapprox(mixture_endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-10)
    @test all(isfinite, mixture_endpoint.lnphi)

    @test_throws ArgumentError evaluate_pressure(-1.0, rho, x, m, s, e, kk)
    @test_throws ArgumentError evaluate_pressure(T, -1.0, x, m, s, e, kk)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.2, 0.2], m, s, e, kk)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m[1:1], s, e, kk)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, s, e, [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, s, e, mw, kk, "stable")
    @test_throws ArgumentError evaluate_state(T, 1.0e6, x, m, s, e, mw, kk, "unknown")
end

@testset "Disclosed binary bubble references" begin
    cases = [
        (110.0, (1, 2), 0.20, 0.03, 472579.46698263625, 0.8243041722003566,
         26193.127074656597, 566.9511016425299),
        (110.0, (1, 2), 0.50, 0.03, 852398.2826599112, 0.9179732310657825,
         25429.619792173275, 1104.2535359385286),
        (110.0, (1, 2), 0.80, 0.03, 1181814.649573612, 0.9631577839247548,
         23920.71290166181, 1657.1571345689167),
        (230.0, (2, 3), 0.20, 0.00, 1896717.7223157017, 0.9344545956945454,
         14056.40663214564, 1111.4098042329963),
        (230.0, (2, 3), 0.50, 0.00, 4772200.340716228, 0.9575369907804114,
         15309.891320543467, 3442.9827935899625),
        (230.0, (2, 3), 0.65, 0.00, 6287002.442730186, 0.9527438055981285,
         15545.320036513773, 5413.734386659328),
        (320.0, (3, 4), 0.20, 0.00, 303604.0263022044, 0.8587860522549415,
         7852.118129114919, 120.03412025846812),
        (320.0, (3, 4), 0.50, 0.00, 730617.8159013254, 0.956006051786532,
         8788.39269658902, 307.0783460380258),
        (320.0, (3, 4), 0.80, 0.00, 1219911.885996888, 0.9865035641696666,
         9816.185787641556, 557.6382807353906)
    ]
    for (T, ids, x1, k, pref, yref, rlref, rvref) in cases
        m, s, e, mw, kk = parameters(ids, k)
        x = [x1, 1.0 - x1]
        b = bubble_point(T, x, m, s, e, mw, kk)
        @test b.converged
        if b.converged
            @test isapprox(b.P_Pa, pref; rtol=0.005, atol=1000.0)
            @test abs(b.y_vapor[1] - yref) <= 0.001
            @test isapprox(b.rho_liquid_mol_m3, rlref; rtol=0.005, atol=0.1)
            @test isapprox(b.rho_vapor_mol_m3, rvref; rtol=0.005, atol=0.1)
            @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
            L = evaluate_state(T, b.P_Pa, x, m, s, e, mw, kk, "liquid")
            V = evaluate_state(T, b.P_Pa, b.y_vapor, m, s, e, mw, kk, "vapor")
            @test L.converged && V.converged
            if L.converged && V.converged
                residual = log.(x) + L.lnphi - log.(b.y_vapor) - V.lnphi
                @test maximum(abs.(residual)) < 1.0e-6
            end
        end
    end
end