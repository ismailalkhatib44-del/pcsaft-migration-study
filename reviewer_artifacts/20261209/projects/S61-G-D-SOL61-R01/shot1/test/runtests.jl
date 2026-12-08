using Test
using FrozenPCSAFT

include("public_cases.jl")

const RTEST = 8.31446261815324

@testset "Frozen public states" begin
    for (c1, c2, T, P, x1, rhoref, Zref, Aref, Href, Sref) in PUBLIC_ROWS
        q = public_inputs(c1, c2, x1)
        s = evaluate_state(T, P, q.x, q.m, q.sigma, q.epsilon,
                           q.mass, q.kij, "stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, rhoref; rtol=3.0e-4, atol=0.03)
            @test isapprox(s.Z, Zref; rtol=1.0e-5, atol=6.0e-5)
            @test isapprox(s.Ares_J_mol, Aref; rtol=2.0e-4, atol=0.20)
            @test isapprox(s.Hres_J_mol, Href; rtol=2.0e-4, atol=0.20)
            @test abs(s.Sres_J_mol_K - Sref) <=
                  5.0e-3 + 5.0e-3 * abs(Sref)
            @test isapprox(P, s.rho_mol_m3 * RTEST * T * s.Z; rtol=1.0e-8)
            @test isapprox(s.Sres_TP_J_mol_K,
                           s.Sres_J_mol_K + RTEST * log(s.Z);
                           rtol=1.0e-12, atol=1.0e-12)
            @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                           s.Gres_J_mol; rtol=1.0e-10, atol=1.0e-7)
            @test isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                           s.Ares_J_mol + RTEST * T * (s.Z - 1.0);
                           rtol=1.0e-10, atol=1.0e-7)
            @test isapprox(sum(q.x .* s.lnphi),
                           s.Gres_J_mol / (RTEST * T); atol=1.0e-10)

            fixed = evaluate_pressure(T, s.rho_mol_m3, q.x, q.m,
                                      q.sigma, q.epsilon, q.kij)
            @test fixed.converged
            @test isapprox(fixed.P_Pa, P; rtol=1.0e-8)
            @test isapprox(fixed.Ares_J_mol, s.Ares_J_mol; atol=1.0e-8)
        end
    end
end

@testset "Input validation and ideal limit" begin
    q = public_inputs(:CH4, nothing, 1.0)
    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e5, q.x, q.m, q.sigma, q.epsilon, q.mass, q.kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, q.x, q.m, q.sigma, q.epsilon, q.mass, q.kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [0.5], q.m, q.sigma, q.epsilon, q.mass, q.kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, q.x, q.m, q.sigma, q.epsilon, q.mass, q.kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, q.x, q.m, q.sigma, q.epsilon, q.kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [1.0, 0.0], q.m, q.sigma, q.epsilon, q.kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, q.x, [-1.0], q.sigma, q.epsilon, q.kij)
    @test_throws DomainError evaluate_pressure(
        300.0, 1.0e8, q.x, q.m, q.sigma, q.epsilon, q.kij)

    mix = public_inputs(:N2, :CH4, 0.4)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, mix.x, mix.m, mix.sigma, mix.epsilon,
        [0.0 0.03; 0.02 0.0])
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [-0.1, 1.1], mix.m, mix.sigma, mix.epsilon, mix.kij)

    z = evaluate_pressure(300.0, 0.0, q.x, q.m, q.sigma, q.epsilon, q.kij)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1.0e-5, mix.x, mix.m,
                               mix.sigma, mix.epsilon, mix.kij)
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
    @test abs(dilute.Ares_J_mol) < 1.0e-4
end

@testset "Independent thermodynamic derivative checks" begin
    q = public_inputs(:N2, :CH4, 0.4)
    T = 300.0
    rho0 = 3000.0
    p0 = evaluate_pressure(T, rho0, q.x, q.m, q.sigma, q.epsilon, q.kij)
    @test p0.P_Pa > 0.0
    s = evaluate_state(T, p0.P_Pa, q.x, q.m, q.sigma, q.epsilon,
                       q.mass, q.kij, "stable")
    @test s.converged
    rho = s.rho_mol_m3

    hr = rho * 2.0e-4
    plus = evaluate_pressure(T, rho + hr, q.x, q.m, q.sigma, q.epsilon, q.kij)
    minus = evaluate_pressure(T, rho - hr, q.x, q.m, q.sigma, q.epsilon, q.kij)
    ar = (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * hr * RTEST * T)
    p_fd = RTEST * T * rho * (1.0 + rho * ar)
    @test isapprox(p_fd, p0.P_Pa; rtol=2.0e-7)
    dp_fd = (plus.P_Pa - minus.P_Pa) / (2.0 * hr)
    base = evaluate_pressure(T, rho, q.x, q.m, q.sigma, q.epsilon, q.kij)
    @test isapprox(dp_fd, base.dP_drho_mol_m3; rtol=2.0e-7)

    ht = 0.005
    tp = evaluate_pressure(T + ht, rho, q.x, q.m, q.sigma, q.epsilon, q.kij)
    tm = evaluate_pressure(T - ht, rho, q.x, q.m, q.sigma, q.epsilon, q.kij)
    at = (tp.Ares_J_mol / (RTEST * (T + ht)) -
          tm.Ares_J_mol / (RTEST * (T - ht))) / (2.0 * ht)
    h_fd = RTEST * T * (s.Z - 1.0 - T * at)
    @test isapprox(h_fd, s.Hres_J_mol; rtol=2.0e-7, atol=1.0e-5)

    # Public entropy is the negative derivative of dimensional molar Ares
    # at fixed density and composition. Pressure-reference entropy follows
    # by the separate A.47 reference-state conversion.
    s_fd = -(tp.Ares_J_mol - tm.Ares_J_mol) / (2.0 * ht)
    @test isapprox(s_fd, s.Sres_J_mol_K; rtol=2.0e-7, atol=1.0e-7)
    @test isapprox(s_fd + RTEST * log(s.Z), s.Sres_TP_J_mol_K;
                   rtol=2.0e-7, atol=1.0e-7)

    # Differentiate total residual Helmholtz energy with respect to
    # component moles at fixed volume, rather than repeating the
    # unrestricted-composition formula used by the implementation.
    volume = 1.0 / rho
    hn = 1.0e-5
    for k in 1:2
        np = copy(q.x)
        nm = copy(q.x)
        np[k] += hn
        nm[k] -= hn
        Np, Nm = sum(np), sum(nm)
        pp = evaluate_pressure(T, Np / volume, np ./ Np, q.m,
                               q.sigma, q.epsilon, q.kij)
        pm = evaluate_pressure(T, Nm / volume, nm ./ Nm, q.m,
                               q.sigma, q.epsilon, q.kij)
        mu = (Np * pp.Ares_J_mol - Nm * pm.Ares_J_mol) / (2.0 * hn)
        lnphi_fd = mu / (RTEST * T) - log(s.Z)
        @test isapprox(lnphi_fd, s.lnphi[k]; rtol=2.0e-7, atol=2.0e-8)
    end
end

@testset "Component permutation and zero-fraction endpoints" begin
    q = public_inputs(:propane, :hexane, 0.25)
    T, P = 548.15, 8.0e6
    a = evaluate_state(T, P, q.x, q.m, q.sigma, q.epsilon,
                       q.mass, q.kij, "stable")
    order = [2, 1]
    b = evaluate_state(T, P, q.x[order], q.m[order], q.sigma[order],
                       q.epsilon[order], q.mass[order], q.kij[order, order],
                       "stable")
    @test a.converged && b.converged
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-8)
    @test isapprox(a.Hres_J_mol, b.Hres_J_mol; rtol=1.0e-8)
    @test isapprox(a.lnphi[order], b.lnphi; rtol=1.0e-8, atol=1.0e-9)

    mix = public_inputs(:CH4, :propane, 1.0)
    pure = public_inputs(:CH4, nothing, 1.0)
    c = evaluate_state(300.0, 1.0e6, mix.x, mix.m, mix.sigma,
                       mix.epsilon, mix.mass, mix.kij, "stable")
    d = evaluate_state(300.0, 1.0e6, pure.x, pure.m, pure.sigma,
                       pure.epsilon, pure.mass, pure.kij, "stable")
    @test c.converged && d.converged
    @test all(isfinite, c.lnphi)
    @test isapprox(c.rho_mol_m3, d.rho_mol_m3; rtol=1.0e-8)
    @test isapprox(c.lnphi[1], d.lnphi[1]; atol=1.0e-9)
end

@testset "Saturation and binary bubble equality" begin
    pure = public_inputs(:CH4, nothing, 1.0)
    sat = bubble_point(150.0, pure.x, pure.m, pure.sigma, pure.epsilon,
                       pure.mass, pure.kij)
    @test sat.converged
    if sat.converged
        @test sat.P_Pa > 0.0
        @test sat.rho_liquid_mol_m3 > sat.rho_vapor_mol_m3
        liquid = evaluate_state(150.0, sat.P_Pa, pure.x, pure.m, pure.sigma,
                                pure.epsilon, pure.mass, pure.kij, "liquid")
        vapor = evaluate_state(150.0, sat.P_Pa, pure.x, pure.m, pure.sigma,
                               pure.epsilon, pure.mass, pure.kij, "vapor")
        @test liquid.converged && vapor.converged
        @test isapprox(liquid.lnphi[1], vapor.lnphi[1]; atol=5.0e-8)
    end

    q = public_inputs(:propane, :hexane, 0.5)
    bubble = bubble_point(350.0, q.x, q.m, q.sigma, q.epsilon, q.mass, q.kij)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=2.0e-15)
        @test all(t -> 0.0 <= t <= 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(350.0, bubble.P_Pa, q.x, q.m, q.sigma,
                                q.epsilon, q.mass, q.kij, "liquid")
        vapor = evaluate_state(350.0, bubble.P_Pa, bubble.y_vapor, q.m,
                               q.sigma, q.epsilon, q.mass, q.kij, "vapor")
        @test liquid.converged && vapor.converged
        error = log.(q.x) .+ liquid.lnphi .-
                log.(bubble.y_vapor) .- vapor.lnphi
        @test maximum(abs, error) < 1.0e-7
    end
end