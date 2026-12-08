using Test
using PCSAFT

# Parameter and reference tables are used only in tests.
const COMPONENTS = Dict(
    :N2 => (1.2414, 3.2992, 89.223, 28.0134),
    :CH4 => (1.0000, 3.7039, 150.030, 16.0425),
    :propane => (2.0020, 3.6184, 208.110, 44.0956),
    :hexane => (3.0576, 3.7983, 236.770, 86.1754)
)

function inputs(names, k)
    rows = [COMPONENTS[name] for name in names]
    m = [row[1] for row in rows]
    sigma = [row[2] for row in rows]
    epsilon = [row[3] for row in rows]
    masses = [row[4] for row in rows]
    kij = zeros(length(rows), length(rows))
    if length(rows) == 2
        kij[1, 2] = k
        kij[2, 1] = k
    end
    return m, sigma, epsilon, masses, kij
end

# names, Celsius, bar, x1, kij, rho, Ares, Hres, Sres(T,rho)
const STATES = [
    ((:N2,), 25.0, 10.0, 1.0, 0.0, 404.64, -7.9182, -68.22, -0.1768),
    ((:N2,), 25.0, 100.0, 1.0, 0.0, 4062.73, -50.5755, -608.18, -1.8113),
    ((:CH4,), 25.0, 10.0, 1.0, 0.0, 411.07, -46.8815, -163.74, -0.2367),
    ((:CH4,), 25.0, 100.0, 1.0, 0.0, 4815.90, -478.8895, -1693.05, -2.7223),
    ((:propane,), 150.0, 10.0, 1.0, 0.0, 301.06, -199.8159, -615.21, -0.5170),
    ((:propane,), 150.0, 100.0, 1.0, 0.0, 5864.61, -2836.5004, -8681.56, -9.5284),
    ((:hexane,), 275.0, 10.0, 1.0, 0.0, 243.31, -462.6493, -1444.48, -0.9745),
    ((:hexane,), 275.0, 100.0, 1.0, 0.0, 4475.52, -5208.2323, -17111.90, -17.4778),
    ((:N2, :CH4), 25.0, 20.0, 0.5, 0.03, 822.09, -47.8709, -216.35, -0.4103),
    ((:N2, :CH4), 25.0, 80.0, 0.25, 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
    ((:N2, :CH4), 25.0, 80.0, 0.5, 0.03, 3431.49, -177.2957, -837.18, -1.7182),
    ((:N2, :CH4), 25.0, 80.0, 0.75, 0.03, 3333.73, -103.8937, -651.16, -1.5698),
    ((:CH4, :propane), 150.0, 20.0, 0.5, 0.0, 596.37, -169.1060, -580.44, -0.5830),
    ((:CH4, :propane), 150.0, 80.0, 0.25, 0.0, 3259.66, -1287.0971, -4100.81, -4.1349),
    ((:CH4, :propane), 150.0, 80.0, 0.5, 0.0, 2751.76, -706.2933, -2441.60, -2.6569),
    ((:CH4, :propane), 150.0, 80.0, 0.75, 0.0, 2483.84, -339.8320, -1374.14, -1.7414),
    ((:propane, :hexane), 275.0, 20.0, 0.5, 0.0, 491.64, -512.7661, -1676.75, -1.2304),
    ((:propane, :hexane), 275.0, 80.0, 0.25, 0.0, 3525.82, -3623.4371, -11748.81, -10.6481),
    ((:propane, :hexane), 275.0, 80.0, 0.5, 0.0, 2820.63, -2363.0848, -7785.79, -6.7525),
    ((:propane, :hexane), 275.0, 80.0, 0.75, 0.0, 2363.49, -1472.5881, -5068.77, -4.4211)
]

const FUGACITY = Dict(
    9 => (0.99638409300051378, 0.96594491322778897),
    10 => (1.0085434844332986, 0.86816902826881492),
    11 => (0.99261692620723663, 0.87639600879985691),
    12 => (0.98428009751892209, 0.8886797414182882),
    13 => (1.0040696264200901, 0.90671171562744468),
    14 => (1.137034581456116, 0.63532219578890803)
)

@testset "Public homogeneous states and fugacity" begin
    for (index, row) in enumerate(STATES)
        names, tc, pb, x1, k, rho, ar, hr, sr = row
        m, sigma, epsilon, masses, kij = inputs(names, k)
        x = length(names) == 1 ? [1.0] : [x1, 1 - x1]
        T, P = tc + 273.15, pb * 1e5
        s = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, rho; rtol=4e-4, atol=0.02)
            @test isapprox(s.Ares_J_mol, ar; rtol=4e-4, atol=0.08)
            @test isapprox(s.Hres_J_mol, hr; rtol=4e-4, atol=0.5)
            @test isapprox(s.Sres_J_mol_K, sr; rtol=1e-3, atol=0.004)
            @test isapprox(s.Z, P / (s.rho_mol_m3 * R * T); rtol=2e-8)
            q = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
            @test q.converged
            @test isapprox(q.P_Pa, P; rtol=2e-8)
            @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                           s.Gres_J_mol; rtol=1e-10, atol=1e-8)
            @test isapprox(sum(x .* s.lnphi) * R * T,
                           s.Gres_J_mol; rtol=1e-10, atol=1e-8)
            if haskey(FUGACITY, index)
                for i in eachindex(x)
                    @test isapprox(exp(s.lnphi[i]), FUGACITY[index][i];
                                   rtol=1e-3, atol=1e-5)
                end
            end
        end
    end
end

# names, T, liquid x1, kij, P, vapor y1, liquid rho, vapor rho
const BUBBLES = [
    ((:N2, :CH4), 110.0, 0.20, 0.03, 472579.46698263625,
     0.8243041722003566, 26193.127074656597, 566.9511016425299),
    ((:N2, :CH4), 110.0, 0.50, 0.03, 852398.2826599112,
     0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    ((:N2, :CH4), 110.0, 0.80, 0.03, 1181814.649573612,
     0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    ((:CH4, :propane), 230.0, 0.20, 0.0, 1896717.7223157017,
     0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    ((:CH4, :propane), 230.0, 0.50, 0.0, 4772200.340716228,
     0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    ((:CH4, :propane), 230.0, 0.65, 0.0, 6287002.442730186,
     0.9527438055981285, 15545.320036513773, 5413.734386659328),
    ((:propane, :hexane), 320.0, 0.20, 0.0, 303604.0263022044,
     0.8587860522549415, 7852.118129114919, 120.03412025846812),
    ((:propane, :hexane), 320.0, 0.50, 0.0, 730617.8159013254,
     0.956006051786532, 8788.39269658902, 307.0783460380258),
    ((:propane, :hexane), 320.0, 0.80, 0.0, 1219911.885996888,
     0.9865035641696666, 9816.185787641556, 557.6382807353906)
]

@testset "Public binary bubble points" begin
    for row in BUBBLES
        names, T, x1, k, P, y1, rhol, rhov = row
        m, sigma, epsilon, masses, kij = inputs(names, k)
        x = [x1, 1 - x1]
        b = bubble_point(T, x, m, sigma, epsilon, masses, kij)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - P) <= 0.005 * P + 1000
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test abs(b.rho_liquid_mol_m3 - rhol) <= 0.005 * rhol + 0.1
            @test abs(b.rho_vapor_mol_m3 - rhov) <= 0.005 * rhov + 0.1
            @test isapprox(sum(b.y_vapor), 1.0; atol=2e-15)
            @test all(v -> 0 < v < 1, b.y_vapor)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
            @test b.fugacity_residual < 1e-7
            pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x,
                                   m, sigma, epsilon, kij)
            pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor,
                                   m, sigma, epsilon, kij)
            @test isapprox(pl.P_Pa, b.P_Pa; rtol=2e-8)
            @test isapprox(pv.P_Pa, b.P_Pa; rtol=2e-8)
        end
    end
end

@testset "Thermodynamic identities and parameter invariance" begin
    m, sigma, epsilon, masses, kij = inputs((:CH4, :propane), 0.017)
    x = [0.37, 0.63]
    T, P = 410.0, 4e6
    s = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
    @test s.converged
    rho = s.rho_mol_m3
    dr = rho * 1e-4
    ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, kij).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(s.Z - 1, rho * (ap - am) / (2 * dr * R * T);
                   rtol=2e-6, atol=2e-8)

    dt = T * 1e-4
    atp = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    atm = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    ufd = s.Ares_J_mol - T * (atp - atm) / (2 * dt)
    @test isapprox(s.Ures_J_mol, ufd; rtol=2e-6, atol=1e-5)

    perm = [2, 1]
    sp = evaluate_state(T, P, x[perm], m[perm], sigma[perm],
                        epsilon[perm], masses[perm], kij[perm, perm], "stable")
    @test sp.converged
    @test isapprox(sp.rho_mol_m3, rho; rtol=1e-10)
    @test isapprox(sp.lnphi, s.lnphi[perm]; rtol=1e-9, atol=1e-10)

    sm = evaluate_state(T, P, x, m, sigma, epsilon, 2 .* masses, kij, "stable")
    @test isapprox(sm.rho_mol_m3, rho; rtol=1e-12)
    @test isapprox(sm.rho_mass_kg_m3, 2 * s.rho_mass_kg_m3; rtol=1e-12)

    ideal = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test ideal.converged
    @test ideal.P_Pa == 0.0
    @test ideal.Z == 1.0
    @test ideal.Ares_J_mol == 0.0

    dilute = evaluate_pressure(T, 1e-6, x, m, sigma, epsilon, kij)
    @test abs(dilute.Z - 1) < 1e-8
end

@testset "Input validation and endpoint saturation" begin
    m, sigma, epsilon, masses, kij = inputs((:N2, :CH4), 0.03)
    @test_throws ArgumentError evaluate_pressure(
        -1.0, 100.0, [0.5, 0.5], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [0.5, 0.5], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.4, 0.4], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [-0.1, 1.1], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], m, sigma[1:1], epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], m, sigma, epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [0.5, 0.5], m, sigma, epsilon, masses, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [0.5, 0.5], m, sigma, epsilon, masses, kij, "invalid")

    endpoint = bubble_point(110.0, [0.0, 1.0],
                            m, sigma, epsilon, masses, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3 > 0
        @test endpoint.fugacity_residual < 1e-7
    end
end