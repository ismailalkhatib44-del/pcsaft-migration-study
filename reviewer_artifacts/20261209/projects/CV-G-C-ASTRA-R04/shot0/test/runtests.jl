using Test
using LinearAlgebra
using GrossPCSAFT

@testset "Hard-sphere and ideal-gas limits" begin
    T = 300.0
    sigma = 3.5
    eta = 0.25
    d = 0.88 * sigma
    rho = eta / ((pi / 6.0) * d^3 * AVOGADRO * 1.0e-30)
    p = evaluate_pressure(T, rho, [1.0], [1.0], [sigma], [0.0], zeros(1, 1))
    zcs = (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3
    acs = (4.0 * eta - 3.0 * eta^2) / (1.0 - eta)^2
    @test p.converged
    @test isapprox(p.Z, zcs; rtol=2.0e-13)
    @test isapprox(p.Ares_J_mol / (R * T), acs; rtol=2.0e-13)

    z = evaluate_pressure(T, 0.0, [1.0], [1.0], [3.7039], [150.03], zeros(1, 1))
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
end

@testset "Thermodynamic derivative identities" begin
    T, rho = 310.0, 900.0
    x = [0.35, 0.65]
    m = [1.0, 2.002]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    kij = [0.0 0.017; 0.017 0.0]
    pressure(t, r) = evaluate_pressure(t, r, x, m, sigma, epsilon, kij)
    p = pressure(T, rho)
    dr = rho * 1.0e-4
    ap = pressure(T, rho + dr).Ares_J_mol
    am = pressure(T, rho - dr).Ares_J_mol
    zfd = 1.0 + rho * (ap - am) / (2.0 * dr * R * T)
    @test isapprox(p.Z, zfd; rtol=2.0e-7)

    s = evaluate_state(T, p.P_Pa, x, m, sigma, epsilon, mass, kij, "vapor")
    @test s.converged
    @test isapprox(s.rho_mol_m3, rho; rtol=2.0e-8)
    dt = T * 1.0e-4
    at = (pressure(T + dt, rho).Ares_J_mol / (R * (T + dt)) -
          pressure(T - dt, rho).Ares_J_mol / (R * (T - dt))) / (2.0 * dt)
    hfd = R * T * (-T * at + p.Z - 1.0)
    svfd = -R * (p.Ares_J_mol / (R * T) + T * at)
    @test isapprox(s.Hres_J_mol, hfd; rtol=2.0e-7)
    @test isapprox(s.Sres_J_mol_K, svfd; rtol=2.0e-7)
    @test isapprox(s.Gres_J_mol, R * T * dot(x, s.lnphi); rtol=2.0e-11)
    @test isapprox(s.Gres_J_mol,
                   s.Hres_J_mol - T * s.Sres_TP_J_mol_K; rtol=2.0e-11)

    # Permuting components must only permute component-valued properties.
    r = [2, 1]
    sp = evaluate_state(T, p.P_Pa, x[r], m[r], sigma[r], epsilon[r],
                        mass[r], kij[r, r], "vapor")
    @test sp.converged
    @test isapprox(sp.rho_mol_m3, s.rho_mol_m3; rtol=2.0e-11)
    @test isapprox(sp.lnphi, s.lnphi[r]; rtol=2.0e-10)

    # Zero mole fractions remain valid for homogeneous-state fugacity.
    endpoint = evaluate_state(300.0, 1.0e5, [1.0, 0.0], m, sigma,
                              epsilon, mass, kij, "vapor")
    @test endpoint.converged
    @test all(isfinite, endpoint.lnphi)
end

@testset "Supplied rounded public reference rows" begin
    fixtures = Dict(
        "N2" => (1.2414, 3.2992, 89.223, 28.0134),
        "CH4" => (1.0, 3.7039, 150.03, 16.0425),
        "propane" => (2.002, 3.6184, 208.11, 44.0956),
        "hexane" => (3.0576, 3.7983, 236.77, 86.1754)
    )
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for row in rows[2:end]
        fields = split(row, ','; keepempty=true)
        names = isempty(fields[2]) ? [fields[1]] : [fields[1], fields[2]]
        pars = [fixtures[name] for name in names]
        T, P, x1, k = parse.(Float64, fields[3:6])
        expected = parse.(Float64, fields[7:11])
        n = length(names)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        kij = n == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
        s = evaluate_state(T, P, x, [v[1] for v in pars],
                           [v[2] for v in pars], [v[3] for v in pars],
                           [v[4] for v in pars], kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, expected[1]; rtol=1.0e-3, atol=0.02)
        @test isapprox(s.Z, expected[2]; rtol=1.0e-3, atol=8.0e-5)
        @test isapprox(s.Ares_J_mol, expected[3]; rtol=1.0e-3, atol=0.02)
        @test isapprox(s.Hres_J_mol, expected[4]; rtol=1.0e-3, atol=0.05)
        @test isapprox(s.Sres_J_mol_K, expected[5]; rtol=2.0e-3, atol=5.0e-4)
    end
end

@testset "Bubble-point balances" begin
    T = 300.0
    x = [0.5, 0.5]
    m = [2.002, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=2.0e-15)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon,
                           mass, kij, "vapor")
        @test l.converged && v.converged
        @test maximum(abs, log.(x) + l.lnphi -
                            log.(b.y_vapor) - v.lnphi) < 2.0e-6
        pl = evaluate_pressure(T, b.rho_liquid_mol_m3,
                               x, m, sigma, epsilon, kij)
        pv = evaluate_pressure(T, b.rho_vapor_mol_m3,
                               b.y_vapor, m, sigma, epsilon, kij)
        @test isapprox(pl.P_Pa, pv.P_Pa; rtol=2.0e-8, atol=1.0e-3)
    end

    ep = bubble_point(150.0, [1.0, 0.0], [1.0, 2.002],
                      [3.7039, 3.6184], [150.03, 208.11],
                      [16.0425, 44.0956], zeros(2, 2))
    @test ep.converged
    if ep.converged
        @test ep.y_vapor == [1.0, 0.0]
        @test ep.rho_liquid_mol_m3 > ep.rho_vapor_mol_m3
    end
end

@testset "Input rejection" begin
    @test_throws ArgumentError evaluate_pressure(
        0.0, 1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 1.0, [1.0], [1.0], [3.7, 3.8], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5, 0.5], [1.0, 2.0], [3.7, 3.8],
        [150.0, 200.0], [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0], [16.0],
        zeros(1, 1), "stable")
end