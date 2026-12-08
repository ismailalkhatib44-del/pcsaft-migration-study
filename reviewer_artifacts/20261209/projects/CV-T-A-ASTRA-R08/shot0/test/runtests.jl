using Test
using TitanPCSAFT

const PARAMETERS = [
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770),
]

function parameters(indices, kij=0.0)
    rows = PARAMETERS[indices]
    mw = [r[1] for r in rows]
    m = [r[2] for r in rows]
    sigma = [r[3] for r in rows]
    epsilon = [r[4] for r in rows]
    k = zeros(length(indices), length(indices))
    if length(indices) == 2
        k[1, 2] = k[2, 1] = kij
    end
    return m, sigma, epsilon, mw, k
end

# Supplied public references: validation fixtures only.
# indices, T, P, x1, kij, rho, Z, Ares, Hres, Sres(T,rho)
const STATES = [
    ([1], 298.15, 1e6, 1.0, 0.0, 404.64, .9969, -7.9182, -68.22, -.1768),
    ([1], 298.15, 1e7, 1.0, 0.0, 4062.73, .9929, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1e6, 1.0, 0.0, 411.07, .9813, -46.8815, -163.74, -.2367),
    ([2], 298.15, 1e7, 1.0, 0.0, 4815.90, .8376, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1e6, 1.0, 0.0, 301.06, .9441, -199.8159, -615.21, -.5170),
    ([3], 423.15, 1e7, 1.0, 0.0, 5864.61, .4847, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1e6, 1.0, 0.0, 243.31, .9018, -462.6493, -1444.48, -.9745),
    ([4], 548.15, 1e7, 1.0, 0.0, 4475.52, .4903, -5208.2323, -17111.90, -17.4778),
    ([1,2], 298.15, 2e6, .50, .03, 822.09, .9814, -47.8709, -216.35, -.4103),
    ([1,2], 298.15, 8e6, .25, .03, 3561.67, .9061, -269.2326, -1067.81, -1.8976),
    ([1,2], 298.15, 8e6, .50, .03, 3431.49, .9405, -177.2957, -837.18, -1.7182),
    ([1,2], 298.15, 8e6, .75, .03, 3333.73, .9680, -103.8937, -651.16, -1.5698),
    ([2,3], 423.15, 2e6, .50, .00, 596.37, .9532, -169.1060, -580.44, -.5830),
    ([2,3], 423.15, 8e6, .25, .00, 3259.66, .6976, -1287.0971, -4100.81, -4.1349),
    ([2,3], 423.15, 8e6, .50, .00, 2751.76, .8263, -706.2933, -2441.60, -2.6569),
    ([2,3], 423.15, 8e6, .75, .00, 2483.84, .9155, -339.8320, -1374.14, -1.7414),
    ([3,4], 548.15, 2e6, .50, .00, 491.64, .8926, -512.7661, -1676.75, -1.2304),
    ([3,4], 548.15, 8e6, .25, .00, 3525.82, .4978, -3623.4371, -11748.81, -10.6481),
    ([3,4], 548.15, 8e6, .50, .00, 2820.63, .6223, -2363.0848, -7785.79, -6.7525),
    ([3,4], 548.15, 8e6, .75, .00, 2363.49, .7427, -1472.5881, -5068.77, -4.4211),
]

@testset "Public density, pressure and caloric references" begin
    for row in STATES
        ids, T, P, x1, interaction, rho, z, A, H, S = row
        m, sigma, epsilon, mw, k = parameters(ids, interaction)
        x = length(ids) == 1 ? [1.0] : [x1, 1 - x1]
        s = evaluate_state(T, P, x, m, sigma, epsilon, mw, k, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=1e-3, atol=.02)
        @test isapprox(s.Z, z; rtol=1e-4, atol=6e-5)
        @test isapprox(s.Ares_J_mol, A; rtol=1e-3, atol=.02)
        @test isapprox(s.Hres_J_mol, H; rtol=1e-3, atol=.03)
        @test isapprox(s.Sres_J_mol_K, S; rtol=1e-3, atol=.001)
        p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
        @test p.converged
        @test isapprox(p.P_Pa, P; rtol=1e-7)
        @test isapprox(s.Hres_J_mol,
            s.Ares_J_mol + T * s.Sres_J_mol_K + R * T * (s.Z - 1); atol=1e-8)
        @test isapprox(s.Sres_PT_J_mol_K, s.Sres_J_mol_K + R * log(s.Z); atol=1e-12)
        @test isapprox(sum(x .* s.lnphi),
            s.Ares_J_mol / (R * T) + s.Z - 1 - log(s.Z); atol=1e-11)
    end
end

const FUGACITY = [
    (9, .99638409300051378, .96594491322778897),
    (10, 1.0085434844332986, .86816902826881492),
    (11, .99261692620723663, .87639600879985691),
    (12, .98428009751892209, .8886797414182882),
    (13, 1.0040696264200901, .90671171562744468),
    (14, 1.137034581456116, .63532219578890803),
]

@testset "Public fugacity references" begin
    for (index, phi1, phi2) in FUGACITY
        ids, T, P, x1, interaction = STATES[index][1:5]
        m, sigma, epsilon, mw, k = parameters(ids, interaction)
        x = [x1, 1 - x1]
        s = evaluate_state(T, P, x, m, sigma, epsilon, mw, k, "stable")
        @test s.converged
        @test isapprox(s.phi[1], phi1; rtol=.001, atol=1e-5)
        @test isapprox(s.phi[2], phi2; rtol=.001, atol=1e-5)
        perm = [2, 1]
        r = evaluate_state(T, P, x[perm], m[perm], sigma[perm], epsilon[perm],
                           mw[perm], k[perm, perm], "stable")
        @test isapprox(r.rho_mol_m3, s.rho_mol_m3; rtol=1e-10)
        @test isapprox(r.lnphi, s.lnphi[perm]; atol=1e-10)
    end
end

const BUBBLES = [
    ([1,2], 110.0, .20, .03, 472579.46698263625, .8243041722003566, 26193.127074656597, 566.9511016425299),
    ([1,2], 110.0, .50, .03, 852398.2826599112, .9179732310657825, 25429.619792173275, 1104.2535359385286),
    ([1,2], 110.0, .80, .03, 1181814.649573612, .9631577839247548, 23920.71290166181, 1657.1571345689167),
    ([2,3], 230.0, .20, .00, 1896717.7223157017, .9344545956945454, 14056.40663214564, 1111.4098042329963),
    ([2,3], 230.0, .50, .00, 4772200.340716228, .9575369907804114, 15309.891320543467, 3442.9827935899625),
    ([2,3], 230.0, .65, .00, 6287002.442730186, .9527438055981285, 15545.320036513773, 5413.734386659328),
    ([3,4], 320.0, .20, .00, 303604.0263022044, .8587860522549415, 7852.118129114919, 120.03412025846812),
    ([3,4], 320.0, .50, .00, 730617.8159013254, .956006051786532, 8788.39269658902, 307.0783460380258),
    ([3,4], 320.0, .80, .00, 1219911.885996888, .9865035641696666, 9816.185787641556, 557.6382807353906),
]

@testset "Public bubble references and independent phase checks" begin
    for (ids, T, x1, interaction, P, y1, rhoL, rhoV) in BUBBLES
        m, sigma, epsilon, mw, k = parameters(ids, interaction)
        x = [x1, 1 - x1]
        b = bubble_point(T, x, m, sigma, epsilon, mw, k)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - P) <= .005 * P + 1000
            @test abs(b.y_vapor[1] - y1) <= .001
            @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
            @test abs(b.rho_liquid_mol_m3 - rhoL) <= .005 * rhoL + .1
            @test abs(b.rho_vapor_mol_m3 - rhoV) <= .005 * rhoV + .1
            l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mw, k, "liquid")
            v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mw, k, "vapor")
            @test l.converged && v.converged
            @test maximum(abs, log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi) < 1e-6
        end
    end
end

@testset "Limits, derivatives and input validation" begin
    m, sigma, epsilon, mw, k = parameters([1,2], .03)
    x, T, rho = [.3, .7], 270.0, 1500.0
    p = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    drho = rho * 1e-5
    am = evaluate_pressure(T, rho - drho, x, m, sigma, epsilon, k).Ares_J_mol
    ap = evaluate_pressure(T, rho + drho, x, m, sigma, epsilon, k).Ares_J_mol
    @test isapprox(p.Z - 1, rho * (ap - am) / (2 * drho * R * T); rtol=1e-7)
    z0 = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test z0.Z == 1
    @test z0.P_Pa == 0
    @test z0.Ares_J_mol == 0
    dilute = evaluate_state(T, 1.0, x, m, sigma, epsilon, mw, k, "vapor")
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-6)
    @test maximum(abs, dilute.lnphi) < 1e-6
    @test_throws ArgumentError evaluate_pressure(0.0, rho, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [.2,.2], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_state(T, -1.0, x, m, sigma, epsilon, mw, k, "stable")
    @test_throws ArgumentError evaluate_state(T, 1e5, x, m, sigma, epsilon, mw, k, "unknown")
    @test_throws DimensionMismatch evaluate_pressure(T, rho, x, [1.0], sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, sigma, epsilon, [0.0 .1; .2 0.0])
end