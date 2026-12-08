using Test
using GrossPCSAFT

const RG = GrossPCSAFT.R

@testset "Validation and ideal-gas limit" begin
    m, s, e = [1.0], [3.7039], [150.03]
    k = zeros(1, 1)
    q = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, k)
    @test q.converged
    @test q.P_Pa == 0.0
    @test q.Z == 1.0
    @test q.Ares_J_mol == 0.0
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.9], m, s, e, k)
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [1.0], m, s, e, [16.0425], k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [1.0], m, s, e, [16.0425], k, "unknown")
end

@testset "Public homogeneous examples and thermodynamic identities" begin
    # T, P, x, m, sigma, epsilon, mass, kij, density, Ares, Hres
    cases = [
        (298.15, 1.0e6, [1.0], [1.0], [3.7039], [150.03],
         [16.0425], zeros(1, 1), 411.07, -46.8815, -163.74),
        (423.15, 1.0e7, [1.0], [2.002], [3.6184], [208.11],
         [44.0956], zeros(1, 1), 5864.61, -2836.5004, -8681.56),
        (548.15, 1.0e7, [1.0], [3.0576], [3.7983], [236.77],
         [86.1754], zeros(1, 1), 4475.52, -5208.2323, -17111.90),
        (298.15, 2.0e6, [0.5, 0.5], [1.2414, 1.0],
         [3.2992, 3.7039], [89.223, 150.03], [28.0134, 16.0425],
         [0.0 0.03; 0.03 0.0], 822.0940786325233, -47.8709, -216.35)
    ]
    for (T, P, x, m, s, e, mw, k, rho, A, H) in cases
        q = evaluate_state(T, P, x, m, s, e, mw, k, "stable")
        @test q.converged
        @test isapprox(q.rho_mol_m3, rho; rtol=5.0e-4, atol=0.02)
        @test isapprox(q.Ares_J_mol, A; rtol=2.0e-3, atol=0.05)
        @test isapprox(q.Hres_J_mol, H; rtol=2.0e-3, atol=0.2)
        @test isapprox(q.Hres_J_mol - T * q.Sres_TP_J_mol_K,
                       q.Gres_J_mol; rtol=1.0e-11, atol=1.0e-8)
        @test isapprox(q.Sres_TP_J_mol_K - q.Sres_J_mol_K,
                       RG * log(q.Z); rtol=1.0e-11, atol=1.0e-12)
        @test isapprox(q.Hres_J_mol - T * q.Sres_J_mol_K,
                       q.Ares_J_mol + RG * T * (q.Z - 1);
                       rtol=1.0e-11, atol=1.0e-8)
        @test isapprox(sum(x .* q.lnphi) * RG * T,
                       q.Gres_J_mol; rtol=1.0e-11, atol=1.0e-8)
        p = evaluate_pressure(T, q.rho_mol_m3, x, m, s, e, k)
        @test isapprox(p.P_Pa, P; rtol=1.0e-8)
        dr = q.rho_mol_m3 * 1.0e-5
        ap = evaluate_pressure(T, q.rho_mol_m3 + dr, x, m, s, e, k).Ares_J_mol
        am = evaluate_pressure(T, q.rho_mol_m3 - dr, x, m, s, e, k).Ares_J_mol
        zfd = 1 + q.rho_mol_m3 * (ap - am) / (2 * dr * RG * T)
        @test isapprox(q.Z, zfd; rtol=2.0e-7, atol=2.0e-8)

        # Entropy relative to an ideal gas at the same T and density:
        # s^res(T,v) = -(dA^res/dT) at fixed density and composition.
        dt = T * 1.0e-5
        atp = evaluate_pressure(T + dt, q.rho_mol_m3, x, m, s, e, k).Ares_J_mol
        atm = evaluate_pressure(T - dt, q.rho_mol_m3, x, m, s, e, k).Ares_J_mol
        sfd = -(atp - atm) / (2 * dt)
        @test isapprox(q.Sres_J_mol_K, sfd; rtol=2.0e-7, atol=2.0e-8)
    end
end

@testset "All disclosed public entropy references" begin
    # Public fixtures are validation data only; the module contains no case table.
    params = (
        (1.2414, 3.2992, 89.223, 28.0134),
        (1.0000, 3.7039, 150.030, 16.0425),
        (2.0020, 3.6184, 208.110, 44.0956),
        (3.0576, 3.7983, 236.770, 86.1754)
    )

    pure_rows = (
        (1, 298.15, 1.0e6, -0.1768),
        (1, 298.15, 1.0e7, -1.8113),
        (2, 298.15, 1.0e6, -0.2367),
        (2, 298.15, 1.0e7, -2.7223),
        (3, 423.15, 1.0e6, -0.5170),
        (3, 423.15, 1.0e7, -9.5284),
        (4, 548.15, 1.0e6, -0.9745),
        (4, 548.15, 1.0e7, -17.4778)
    )
    for (i, T, P, expected) in pure_rows
        m, s, e, mw = params[i]
        q = evaluate_state(T, P, [1.0], [m], [s], [e], [mw], zeros(1, 1), "stable")
        @test q.converged
        @test abs(q.Sres_J_mol_K - expected) <= 0.005 + 0.005 * abs(expected)
    end

    mixture_rows = (
        (1, 2, 298.15, 2.0e6, 0.50, 0.03, -0.4103),
        (1, 2, 298.15, 8.0e6, 0.25, 0.03, -1.8976),
        (1, 2, 298.15, 8.0e6, 0.50, 0.03, -1.7182),
        (1, 2, 298.15, 8.0e6, 0.75, 0.03, -1.5698),
        (2, 3, 423.15, 2.0e6, 0.50, 0.00, -0.5830),
        (2, 3, 423.15, 8.0e6, 0.25, 0.00, -4.1349),
        (2, 3, 423.15, 8.0e6, 0.50, 0.00, -2.6569),
        (2, 3, 423.15, 8.0e6, 0.75, 0.00, -1.7414),
        (3, 4, 548.15, 2.0e6, 0.50, 0.00, -1.2304),
        (3, 4, 548.15, 8.0e6, 0.25, 0.00, -10.6481),
        (3, 4, 548.15, 8.0e6, 0.50, 0.00, -6.7525),
        (3, 4, 548.15, 8.0e6, 0.75, 0.00, -4.4211)
    )
    for (i, j, T, P, x1, interaction, expected) in mixture_rows
        m = [params[i][1], params[j][1]]
        s = [params[i][2], params[j][2]]
        e = [params[i][3], params[j][3]]
        mw = [params[i][4], params[j][4]]
        k = [0.0 interaction; interaction 0.0]
        q = evaluate_state(T, P, [x1, 1 - x1], m, s, e, mw, k, "stable")
        @test q.converged
        @test abs(q.Sres_J_mol_K - expected) <= 0.005 + 0.005 * abs(expected)
    end
end

@testset "Public mixture fugacities" begin
    m, s, e, mw = [1.2414, 1.0], [3.2992, 3.7039], [89.223, 150.03], [28.0134, 16.0425]
    k = [0.0 0.03; 0.03 0.0]
    rows = [
        (2.0e6, 0.50, 0.9963840930005138, 0.9659449132277890),
        (8.0e6, 0.25, 1.0085434844332986, 0.8681690282688149),
        (8.0e6, 0.50, 0.9926169262072366, 0.8763960087998569),
        (8.0e6, 0.75, 0.9842800975189221, 0.8886797414182882)
    ]
    for (P, x1, f1, f2) in rows
        q = evaluate_state(298.15, P, [x1, 1 - x1], m, s, e, mw, k, "stable")
        @test q.converged
        @test isapprox(q.phi[1], f1; rtol=1.0e-3, atol=1.0e-5)
        @test isapprox(q.phi[2], f2; rtol=1.0e-3, atol=1.0e-5)
    end

    m, s, e, mw = [1.0, 2.002], [3.7039, 3.6184], [150.03, 208.11], [16.0425, 44.0956]
    for (P, x1, f1, f2) in (
        (2.0e6, 0.50, 1.0040696264200901, 0.9067117156274447),
        (8.0e6, 0.25, 1.1370345814561160, 0.6353221957889080))
        q = evaluate_state(423.15, P, [x1, 1 - x1], m, s, e, mw, zeros(2, 2), "stable")
        @test q.converged
        @test isapprox(q.phi[1], f1; rtol=1.0e-3, atol=1.0e-5)
        @test isapprox(q.phi[2], f2; rtol=1.0e-3, atol=1.0e-5)
    end
end

@testset "Public binary bubble examples" begin
    systems = (
        (110.0, [1.2414, 1.0], [3.2992, 3.7039], [89.223, 150.03],
         [28.0134, 16.0425], [0.0 0.03; 0.03 0.0],
         ((0.2, 472579.46698, 0.8243041722, 26193.12707, 566.95110),
          (0.5, 852398.28266, 0.9179732311, 25429.61979, 1104.25354),
          (0.8, 1181814.64957, 0.9631577839, 23920.71290, 1657.15713))),
        (230.0, [1.0, 2.002], [3.7039, 3.6184], [150.03, 208.11],
         [16.0425, 44.0956], zeros(2, 2),
         ((0.2, 1896717.72232, 0.9344545957, 14056.40663, 1111.40980),
          (0.5, 4772200.34072, 0.9575369908, 15309.89132, 3442.98279),
          (0.65, 6287002.44273, 0.9527438056, 15545.32004, 5413.73439))),
        (320.0, [2.002, 3.0576], [3.6184, 3.7983], [208.11, 236.77],
         [44.0956, 86.1754], zeros(2, 2),
         ((0.2, 303604.02630, 0.8587860523, 7852.11813, 120.03412),
          (0.5, 730617.81590, 0.9560060518, 8788.39270, 307.07835),
          (0.8, 1219911.88600, 0.9865035642, 9816.18579, 557.63828)))
    )
    for (T, m, s, e, mw, k, rows) in systems
        for (x1, P, y1, rhoL, rhoV) in rows
            x = [x1, 1 - x1]
            q = bubble_point(T, x, m, s, e, mw, k)
            @test q.converged
            if q.converged
                @test abs(q.P_Pa - P) <= 0.005 * P + 1000
                @test abs(q.y_vapor[1] - y1) <= 0.001
                @test isapprox(sum(q.y_vapor), 1.0; atol=1.0e-14)
                @test abs(q.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
                @test abs(q.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
                @test q.rho_liquid_mol_m3 > q.rho_vapor_mol_m3 > 0
                L = evaluate_state(T, q.P_Pa, x, m, s, e, mw, k, "liquid")
                V = evaluate_state(T, q.P_Pa, q.y_vapor, m, s, e, mw, k, "vapor")
                @test maximum(abs.(log.(x) + L.lnphi -
                                    log.(q.y_vapor) - V.lnphi)) < 1.0e-6
            end
        end
    end
end

@testset "Component permutation" begin
    x = [0.3, 0.7]
    m, s, e = [1.0, 2.002], [3.7039, 3.6184], [150.03, 208.11]
    mw, k = [16.0425, 44.0956], [0.0 0.017; 0.017 0.0]
    a = evaluate_state(410.0, 4.0e6, x, m, s, e, mw, k, "stable")
    b = evaluate_state(410.0, 4.0e6, reverse(x), reverse(m), reverse(s),
                       reverse(e), reverse(mw), k[[2, 1], [2, 1]], "stable")
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(a.Hres_J_mol, b.Hres_J_mol; rtol=1.0e-10)
    @test isapprox(a.Sres_J_mol_K, b.Sres_J_mol_K; rtol=1.0e-10)
    @test maximum(abs.(a.lnphi - reverse(b.lnphi))) < 1.0e-10
end