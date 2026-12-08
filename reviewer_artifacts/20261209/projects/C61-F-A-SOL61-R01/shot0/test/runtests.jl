using Test
using PCSAFT

@testset "Input validation and dilute limit" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    kij = zeros(1, 1)
    p = evaluate_pressure(298.15, 0.0, [1.0], m, sigma, epsilon, kij)
    @test p.converged
    @test p.P_Pa == 0.0
    @test p.Z == 1.0
    @test p.Ares_J_mol == 0.0

    dilute = evaluate_pressure(298.15, 1e-8, [1.0], m, sigma, epsilon, kij)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-10)

    @test_throws ArgumentError evaluate_pressure(
        0.0, 100.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        298.15, -1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        298.15, 100.0, [0.8], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        298.15, 100.0, [1.0], [1.0, 2.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_state(
        298.15, -1.0, [1.0], m, sigma, epsilon, [16.0425], kij, "stable")
end

@testset "Disclosed homogeneous references" begin
    methane = evaluate_state(
        298.15, 1e6, [1.0], [1.0], [3.7039], [150.03],
        [16.0425], zeros(1, 1), "stable")
    @test methane.converged
    @test isapprox(methane.rho_mol_m3, 411.07; rtol=5e-4)
    @test isapprox(methane.Z, 0.9813; atol=1e-4)
    @test isapprox(methane.Ares_J_mol, -46.8815; rtol=5e-4)
    @test isapprox(methane.Hres_J_mol, -163.74; rtol=5e-4)
    @test isapprox(methane.Sres_J_mol_K, -0.2367; atol=0.004)

    x = [0.25, 0.75]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mw, kij, "stable")
    @test s.converged
    @test isapprox(s.rho_mol_m3, 3561.6651338701795; rtol=5e-4)
    @test isapprox(s.phi[1], 1.0085434844332986; rtol=0.001, atol=1e-5)
    @test isapprox(s.phi[2], 0.8681690282688149; rtol=0.001, atol=1e-5)
    @test isapprox(s.Hres_J_mol, -1067.81; rtol=5e-4)
    @test isapprox(s.Sres_J_mol_K, -1.8976; atol=0.004)

    fixed = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    @test fixed.converged
    @test isapprox(fixed.P_Pa, 8e6; rtol=2e-8)
    @test isapprox(dot(x, s.lnphi),
                   s.Gres_TP_J_mol / (R * 298.15); atol=1e-10)
    @test isapprox(s.Sres_TP_J_mol_K,
                   s.Sres_J_mol_K + R * log(s.Z); atol=1e-12)
end

@testset "Independent thermodynamic derivative checks" begin
    T = 350.0
    rho = 1500.0
    x = [0.4, 0.6]
    m = [1.0, 2.002]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mw = [16.0425, 44.0956]
    kij = [0.0 0.02; 0.02 0.0]
    p = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)

    dr = rho * 1e-5
    ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, kij).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, kij).Ares_J_mol
    z_from_energy = 1.0 + rho * (ap - am) / (2.0 * dr * R * T)
    @test isapprox(p.Z, z_from_energy; rtol=2e-7, atol=1e-9)

    s = evaluate_state(T, p.P_Pa, x, m, sigma, epsilon, mw, kij, "vapor")
    @test s.converged
    @test isapprox(s.rho_mol_m3, rho; rtol=1e-7)
    dt = T * 1e-5
    atp = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    atm = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    h_from_energy = p.Ares_J_mol - T * (atp - atm) / (2.0 * dt) +
                    R * T * (p.Z - 1.0)
    @test isapprox(s.Hres_J_mol, h_from_energy; rtol=2e-6, atol=1e-4)
end

@testset "Disclosed bubble examples" begin
    examples = (
        (
            T=110.0, x=[0.5, 0.5],
            m=[1.2414, 1.0], sigma=[3.2992, 3.7039],
            epsilon=[89.223, 150.03], mw=[28.0134, 16.0425], k=0.03,
            pressure=852398.2826599112, y1=0.9179732310657825,
            rl=25429.619792173275, rv=1104.2535359385286
        ),
        (
            T=230.0, x=[0.5, 0.5],
            m=[1.0, 2.002], sigma=[3.7039, 3.6184],
            epsilon=[150.03, 208.11], mw=[16.0425, 44.0956], k=0.0,
            pressure=4772200.340716228, y1=0.9575369907804114,
            rl=15309.891320543467, rv=3442.9827935899625
        ),
        (
            T=230.0, x=[0.65, 0.35],
            m=[1.0, 2.002], sigma=[3.7039, 3.6184],
            epsilon=[150.03, 208.11], mw=[16.0425, 44.0956], k=0.0,
            pressure=6287002.442730186, y1=0.9527438055981285,
            rl=15545.320036513773, rv=5413.734386659328
        ),
        (
            T=320.0, x=[0.5, 0.5],
            m=[2.002, 3.0576], sigma=[3.6184, 3.7983],
            epsilon=[208.11, 236.77], mw=[44.0956, 86.1754], k=0.0,
            pressure=730617.8159013254, y1=0.956006051786532,
            rl=8788.39269658902, rv=307.0783460380258
        )
    )

    for e in examples
        kij = [0.0 e.k; e.k 0.0]
        b = bubble_point(e.T, e.x, e.m, e.sigma, e.epsilon, e.mw, kij)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - e.pressure) <= 0.005 * e.pressure + 1000.0
            @test abs(b.y_vapor[1] - e.y1) <= 0.001
            @test isapprox(sum(b.y_vapor), 1.0; atol=1e-12)
            @test abs(b.rho_liquid_mol_m3 - e.rl) <= 0.005 * e.rl + 0.1
            @test abs(b.rho_vapor_mol_m3 - e.rv) <= 0.005 * e.rv + 0.1
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0

            pl = evaluate_pressure(
                e.T, b.rho_liquid_mol_m3, e.x,
                e.m, e.sigma, e.epsilon, kij)
            pv = evaluate_pressure(
                e.T, b.rho_vapor_mol_m3, b.y_vapor,
                e.m, e.sigma, e.epsilon, kij)
            @test isapprox(pl.P_Pa, b.P_Pa; rtol=5e-8)
            @test isapprox(pv.P_Pa, b.P_Pa; rtol=5e-8)
            equality = log.(e.x) .+ b.lnphi_liquid .-
                       log.(b.y_vapor) .- b.lnphi_vapor
            @test maximum(abs, equality) <= 1e-7
        end
    end
end