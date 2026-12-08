using Test
using TitanPCSAFT

const M = [1.2414, 1.0, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSILON = [89.223, 150.030, 208.110, 236.770]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

function interactions(ids)
    k = zeros(length(ids), length(ids))
    for i in eachindex(ids), j in eachindex(ids)
        if (ids[i] == 1 && ids[j] == 2) || (ids[i] == 2 && ids[j] == 1)
            k[i, j] = 0.03
        end
    end
    return k
end

function state(T, P, ids, x; phase="stable")
    return evaluate_state(T, P, x, M[ids], SIGMA[ids], EPSILON[ids],
                          MASS[ids], interactions(ids), phase)
end

# Reference values are validation data only and are never used by the EOS.
# T, P, component indices, composition, molar density, Z, Ares, Hres, Sres(T,rho)
const PUBLIC_STATES = (
    (298.15, 1e6, [1], [1.0], 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, [1], [1.0], 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, [2], [1.0], 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, [2], [1.0], 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, [3], [1.0], 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, [3], [1.0], 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, [4], [1.0], 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, [4], [1.0], 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, [1,2], [0.5,0.5], 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, [1,2], [0.25,0.75], 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, [1,2], [0.5,0.5], 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, [1,2], [0.75,0.25], 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, [2,3], [0.5,0.5], 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, [2,3], [0.25,0.75], 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, [2,3], [0.5,0.5], 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, [2,3], [0.75,0.25], 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, [3,4], [0.5,0.5], 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, [3,4], [0.25,0.75], 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, [3,4], [0.5,0.5], 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, [3,4], [0.75,0.25], 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
)

@testset "Public density, compressibility, and caloric states" begin
    for row in PUBLIC_STATES
        T, P, ids, x, rho, Z, A, H, S = row
        s = state(T, P, ids, x)
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=1e-4, atol=0.02)
        @test isapprox(s.Z, Z; atol=6e-5)
        @test isapprox(s.Ares_J_mol, A; rtol=0.001, atol=0.03)
        @test isapprox(s.Hres_J_mol, H; rtol=0.001, atol=0.1)
        @test isapprox(s.Sres_J_mol_K, S; rtol=0.003, atol=0.003)
        @test abs(s.pressure_residual) < 1e-7
        @test s.dP_drho_T > 0.0
        p = evaluate_pressure(T, s.rho_mol_m3, x, M[ids], SIGMA[ids],
                              EPSILON[ids], interactions(ids))
        @test p.converged
        @test isapprox(p.P_Pa, P; rtol=1e-7)
    end
end

const PUBLIC_FUGACITY = (
    (298.15, 2e6, [1,2], [0.5,0.5], [0.99638409300051378, 0.96594491322778897]),
    (298.15, 8e6, [1,2], [0.25,0.75], [1.0085434844332986, 0.86816902826881492]),
    (298.15, 8e6, [1,2], [0.5,0.5], [0.99261692620723663, 0.87639600879985691]),
    (298.15, 8e6, [1,2], [0.75,0.25], [0.98428009751892209, 0.8886797414182882]),
    (423.15, 2e6, [2,3], [0.5,0.5], [1.0040696264200901, 0.90671171562744468]),
    (423.15, 8e6, [2,3], [0.25,0.75], [1.137034581456116, 0.63532219578890803]),
)

@testset "Public fugacity coefficients" begin
    for (T, P, ids, x, expected) in PUBLIC_FUGACITY
        s = state(T, P, ids, x)
        for i in eachindex(x)
            @test isapprox(exp(s.lnphi[i]), expected[i]; rtol=0.001, atol=1e-5)
        end
    end
end

@testset "Independent thermodynamic derivatives" begin
    ids = [1,2]
    x = [0.4,0.6]
    T, rho = 298.15, 3000.0
    k = interactions(ids)
    pressure(t, r, xx=x) =
        evaluate_pressure(t, r, xx, M[ids], SIGMA[ids], EPSILON[ids], k)
    p0 = pressure(T, rho)
    s = state(T, p0.P_Pa, ids, x)
    dr = rho * 1e-5
    dAdr = (pressure(T, rho + dr).Ares_J_mol -
            pressure(T, rho - dr).Ares_J_mol) / (2.0 * dr)
    @test isapprox(p0.P_Pa, rho * R * T + rho^2 * dAdr; rtol=2e-6)

    dt = T * 1e-5
    dAdT = (pressure(T + dt, rho).Ares_J_mol -
            pressure(T - dt, rho).Ares_J_mol) / (2.0 * dt)
    @test isapprox(s.Sres_J_mol_K, -dAdT; rtol=2e-6, atol=1e-7)
    @test isapprox(s.Hres_J_mol,
                   p0.Ares_J_mol - T * dAdT + R * T * (p0.Z - 1.0);
                   rtol=2e-6)
    @test isapprox(sum(x .* s.lnphi),
                   p0.Ares_J_mol / (R*T) + p0.Z - 1.0 - log(p0.Z);
                   atol=1e-10)

    # Differentiate extensive residual A at fixed T,V while adding species k.
    for i in 1:2
        dn = 1e-5
        np, nm = copy(x), copy(x)
        np[i] += dn
        nm[i] -= dn
        Np, Nm = sum(np), sum(nm)
        Ap = Np * pressure(T, rho * Np, np ./ Np).Ares_J_mol
        Am = Nm * pressure(T, rho * Nm, nm ./ Nm).Ares_J_mol
        mu = (Ap - Am) / (2.0 * dn)
        @test isapprox(mu / (R*T), s.lnphi[i] + log(s.Z);
                       rtol=2e-6, atol=1e-7)
    end

    permuted = evaluate_state(T, p0.P_Pa, reverse(x), reverse(M[ids]),
                              reverse(SIGMA[ids]), reverse(EPSILON[ids]),
                              reverse(MASS[ids]), k, "stable")
    @test isapprox(permuted.rho_mol_m3, s.rho_mol_m3; rtol=1e-10)
    @test isapprox(permuted.lnphi, reverse(s.lnphi); atol=1e-10)
end

const PUBLIC_BUBBLES = (
    (110.0, [1,2], 0.2, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
    (110.0, [1,2], 0.5, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    (110.0, [1,2], 0.8, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    (230.0, [2,3], 0.2, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    (230.0, [2,3], 0.5, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    (230.0, [2,3], 0.65, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
    (320.0, [3,4], 0.2, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
    (320.0, [3,4], 0.5, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
    (320.0, [3,4], 0.8, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906),
)

@testset "Public binary bubble points" begin
    for (T, ids, x1, P, y1, rhoL, rhoV) in PUBLIC_BUBBLES
        x = [x1, 1.0 - x1]
        b = bubble_point(T, x, M[ids], SIGMA[ids], EPSILON[ids],
                         MASS[ids], interactions(ids))
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test abs(b.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
            @test abs(b.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
            @test abs(sum(b.y_vapor) - 1.0) < 1e-14
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
            l = state(T, b.P_Pa, ids, x; phase="liquid")
            v = state(T, b.P_Pa, ids, b.y_vapor; phase="vapor")
            residual = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
            @test maximum(abs, residual) < 1e-6
        end
    end
end

@testset "Limits, branches, and input validation" begin
    args = ([1.0], [1.0], [3.7039], [150.03], zeros(1,1))
    zero_density = evaluate_pressure(300.0, 0.0, args...)
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0
    @test zero_density.P_Pa == 0.0
    dilute = evaluate_pressure(300.0, 1e-7, args...)
    @test abs(dilute.Z - 1.0) < 1e-9
    @test abs(dilute.Ares_J_mol) < 1e-6

    vapor = state(90.0, 1.5e5, [1,2], [0.2,0.8]; phase="vapor")
    liquid = state(90.0, 1.5e5, [1,2], [0.2,0.8]; phase="liquid")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3

    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, args...)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, args...)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0,
        [0.4], [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0,
        [0.5,0.5], [1.0,1.2], [3.7,3.3], [150.0,90.0], [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0, -1.0,
        [1.0], [1.0], [3.7], [150.0], [16.0], zeros(1,1), "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5,
        [1.0], [1.0], [3.7], [150.0], [16.0], zeros(1,1), "unknown")
end