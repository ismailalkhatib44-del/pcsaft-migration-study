using Test
using PCSAFT

include("public_reference.jl")

@testset "Scalar differentiation" begin
    x = 0.4
    j = PCSAFT.Jet(x, 1.0, 0.0)
    f = exp(j) + log1p(j) + j^3
    @test isapprox(f.v, exp(x) + log1p(x) + x^3; rtol=1e-14)
    @test isapprox(f.d, exp(x) + 1 / (1 + x) + 3x^2; rtol=1e-14)
    @test isapprox(f.d2, exp(x) - 1 / (1 + x)^2 + 6x; rtol=1e-14)
    @test (PCSAFT.Jet(0.0, 1.0, 0.0)^2).d2 == 2.0
end

@testset "Limits, units, and derivatives" begin
    x, m, sigma, epsilon, mass = [1.0], [1.0], [3.7039], [150.03], [16.0425]
    kij = zeros(1, 1)
    p0 = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test p0.converged
    @test p0.P_Pa == 0.0
    @test p0.Z == 1.0
    @test p0.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1e-7, x, m, sigma, epsilon, kij)
    @test isapprox(dilute.Z, 1.0; atol=1e-9)

    T, rho = 300.0, 1000.0
    p = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    s = evaluate_state(T, p.P_Pa, x, m, sigma, epsilon, mass, kij, "stable")
    @test s.converged
    @test isapprox(s.rho_mol_m3, rho; rtol=2e-9)
    @test isapprox(s.rho_mass_kg_m3, rho * mass[1] / 1000; rtol=2e-9)
    @test isapprox(s.Gres_J_mol, s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
                   rtol=2e-12, atol=1e-9)
    @test isapprox(s.Gres_J_mol, PCSAFT.R * T * s.lnphi[1];
                   rtol=2e-12, atol=1e-9)
    @test isapprox(s.Sres_TP_J_mol_K,
                   s.Sres_J_mol_K + PCSAFT.R * log(s.Z);
                   rtol=2e-12, atol=1e-12)
    @test isapprox(s.Hres_J_mol,
                   s.Ares_J_mol + T * s.Sres_J_mol_K +
                   PCSAFT.R * T * (s.Z - 1.0);
                   rtol=2e-12, atol=1e-9)

    hT = 0.003
    Ap = evaluate_pressure(T + hT, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    Am = evaluate_pressure(T - hT, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    ap = Ap / (PCSAFT.R * (T + hT))
    am = Am / (PCSAFT.R * (T - hT))
    Hfd = PCSAFT.R * T * (-T * (ap - am) / (2hT) + p.Z - 1.0)
    @test isapprox(s.Hres_J_mol, Hfd; rtol=2e-7, atol=1e-6)
    Sfd = -(Ap - Am) / (2hT)
    @test isapprox(s.Sres_J_mol_K, Sfd; rtol=2e-7, atol=1e-8)

    hr = 0.01
    pp = evaluate_pressure(T, rho + hr, x, m, sigma, epsilon, kij).P_Pa
    pm = evaluate_pressure(T, rho - hr, x, m, sigma, epsilon, kij).P_Pa
    @test isapprox(p.dP_drho, (pp - pm) / (2hr); rtol=2e-7)
end

@testset "Mixture symmetry and endpoint" begin
    x = [0.3, 0.7]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    kij = [0.0 0.015; 0.015 0.0]
    a = evaluate_state(550.0, 5e6, x, m, sigma, epsilon, mass, kij, "stable")
    b = evaluate_state(550.0, 5e6, reverse(x), reverse(m), reverse(sigma),
                       reverse(epsilon), reverse(mass), kij[2:-1:1, 2:-1:1], "stable")
    @test a.converged && b.converged
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=2e-9)
    @test isapprox(a.lnphi, reverse(b.lnphi); rtol=2e-8, atol=1e-10)
    @test isapprox(a.Gres_J_mol, PCSAFT.R * 550.0 * sum(x .* a.lnphi);
                   rtol=1e-11, atol=1e-8)

    p1 = evaluate_pressure(400.0, 500.0, [1.0, 0.0], m, sigma, epsilon, kij)
    p2 = evaluate_pressure(400.0, 500.0, [1.0], m[1:1], sigma[1:1],
                           epsilon[1:1], zeros(1, 1))
    @test isapprox(p1.P_Pa, p2.P_Pa; rtol=1e-12)
end

@testset "Public states: convergence, entropy, and thermodynamic consistency" begin
    for row in PUBLIC_REFERENCE
        q = reference_inputs(row)
        s = evaluate_state(row.T, row.P, q.x, q.m, q.sigma, q.epsilon,
                           q.mass, q.kij, "stable")
        @test s.converged
        if s.converged
            p = evaluate_pressure(row.T, s.rho_mol_m3, q.x, q.m,
                                  q.sigma, q.epsilon, q.kij)
            @test isapprox(p.P_Pa, row.P; rtol=2e-9, atol=1e-6)
            @test abs(s.Sres_J_mol_K - row.S) <= 0.005 + 0.005 * abs(row.S)
            @test isapprox(s.Hres_J_mol,
                           s.Ares_J_mol + row.T * s.Sres_J_mol_K +
                           PCSAFT.R * row.T * (s.Z - 1.0);
                           rtol=2e-11, atol=1e-8)
            @test isapprox(s.Sres_TP_J_mol_K,
                           s.Sres_J_mol_K + PCSAFT.R * log(s.Z);
                           rtol=2e-11, atol=1e-10)
            @test isapprox(s.Gres_J_mol,
                           s.Hres_J_mol - row.T * s.Sres_TP_J_mol_K;
                           rtol=2e-11, atol=1e-8)
            @test isapprox(s.Gres_J_mol,
                           PCSAFT.R * row.T * sum(q.x .* s.lnphi);
                           rtol=2e-11, atol=1e-8)
        end
    end
end

@testset "Pure and binary coexistence" begin
    sat = bubble_point(150.0, [1.0], [1.0], [3.7039], [150.03],
                       [16.0425], zeros(1, 1))
    @test sat.converged
    if sat.converged
        v = evaluate_state(150.0, sat.P_Pa, [1.0], [1.0], [3.7039],
                           [150.03], [16.0425], zeros(1, 1), "vapor")
        l = evaluate_state(150.0, sat.P_Pa, [1.0], [1.0], [3.7039],
                           [150.03], [16.0425], zeros(1, 1), "liquid")
        @test v.converged && l.converged
        @test l.rho_mol_m3 > v.rho_mol_m3
        @test isapprox(l.lnphi[1], v.lnphi[1]; atol=2e-7)
    end

    x = [0.5, 0.5]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    b = bubble_point(350.0, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        l = evaluate_state(350.0, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(350.0, b.P_Pa, b.y_vapor, m, sigma, epsilon,
                           mass, kij, "vapor")
        @test l.converged && v.converged
        @test maximum(abs, log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi) < 5e-7
    end
end

@testset "Input validation" begin
    @test_throws ArgumentError evaluate_pressure(0.0, 10.0, [1.0], [1.0],
                                                 [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], [1.0],
                                                 [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.9], [1.0],
                                                 [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5, 0.5],
                                                 [1.0, 2.0], [3.7, 3.8],
                                                 [150.0, 200.0], [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0], [1.0], [3.7],
                                               [150.0], [16.0], zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], [1.0], [3.7],
                                               [150.0], [16.0], zeros(1, 1), "unknown")
    @test_throws DomainError evaluate_pressure(300.0, 1e9, [1.0], [1.0],
                                               [3.7], [150.0], zeros(1, 1))
end