using Test
using PCSAFT

const M = [1.0000, 2.0020]
const SIGMA = [3.7039, 3.6184]
const EPSILON = [150.030, 208.110]
const MASS = [16.0425, 44.0956]
const KIJ = zeros(2, 2)

function derivative5(f, x, h)
    (f(x - 2h) - 8f(x - h) + 8f(x + h) - f(x + 2h)) / (12h)
end

@testset "Input validation" begin
    @test_throws ArgumentError evaluate_pressure(
        0.0, 100.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.4, 0.4], M, SIGMA, EPSILON, KIJ)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], M, SIGMA, EPSILON,
        [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [0.5, 0.5], M, SIGMA, EPSILON, MASS, KIJ, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, [0.5, 0.5], M, SIGMA, EPSILON,
        MASS, KIJ, "unknown")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, [0.5, 0.5], M, SIGMA, EPSILON,
        [16.0], KIJ, "stable")
end

@testset "Ideal-gas and hard-sphere limits" begin
    zero_state = evaluate_pressure(
        300.0, 0.0, [0.4, 0.6], M, SIGMA, EPSILON, KIJ)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(
        300.0, 1.0e-6, [0.4, 0.6], M, SIGMA, EPSILON, KIJ)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)

    T = 300.0
    rho = 10000.0
    sigma = 3.0
    epsilon = 1.0e-12
    d = sigma * (1.0 - 0.12 * exp(-3.0 * epsilon / T))
    eta = rho * AVOGADRO * 1.0e-30 * (pi / 6.0) * d^3
    expected_Z = (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3
    expected_a = (4.0 * eta - 3.0 * eta^2) / (1.0 - eta)^2
    hs = evaluate_pressure(T, rho, [1.0], [1.0], [sigma],
                           [epsilon], zeros(1, 1))
    @test hs.converged
    @test isapprox(hs.Z, expected_Z; rtol=1.0e-10)
    @test isapprox(hs.Ares_J_mol / (R * T), expected_a; rtol=1.0e-10)

    invalid_dense = evaluate_pressure(
        300.0, 1.0e9, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test !invalid_dense.converged
end

@testset "Pressure and energy derivative" begin
    T = 320.0
    rho = 1000.0
    x = [0.4, 0.6]
    p = evaluate_pressure(T, rho, x, M, SIGMA, EPSILON, KIJ)
    @test p.converged
    f(r) = evaluate_pressure(T, r, x, M, SIGMA, EPSILON, KIJ).Ares_J_mol / (R * T)
    da = derivative5(f, rho, 1.0e-3 * rho)
    @test isapprox(p.Z, 1.0 + rho * da; rtol=1.0e-7, atol=1.0e-9)
    @test isapprox(p.P_Pa, R * T * rho * p.Z; rtol=1.0e-13)
end

@testset "State properties and thermodynamic identities" begin
    T = 423.15
    P = 8.0e6
    x = [0.5, 0.5]
    s = evaluate_state(T, P, x, M, SIGMA, EPSILON, MASS, KIJ, "stable")
    @test s.converged
    if s.converged
        pp = evaluate_pressure(T, s.rho_mol_m3, x, M, SIGMA, EPSILON, KIJ)
        @test pp.converged
        @test isapprox(pp.P_Pa, P; rtol=5.0e-8)
        @test isapprox(pp.Z, s.Z; rtol=1.0e-10)
        @test isapprox(pp.Ares_J_mol, s.Ares_J_mol; rtol=1.0e-10)
        @test isapprox(s.Gres_J_mol,
                       s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
                       rtol=1.0e-11, atol=1.0e-8)
        @test isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                       s.Ares_J_mol + R * T * (s.Z - 1.0);
                       rtol=1.0e-11, atol=1.0e-8)
        @test isapprox(s.Sres_TP_J_mol_K,
                       s.Sres_J_mol_K + R * log(s.Z);
                       rtol=1.0e-12, atol=1.0e-12)
        @test isapprox(s.Gres_J_mol / (R * T), sum(x .* s.lnphi);
                       rtol=1.0e-10, atol=1.0e-10)
        @test isapprox(s.rho_kg_m3,
                       s.rho_mol_m3 * sum(x .* MASS) * 1.0e-3;
                       rtol=1.0e-14)
        at(t) = evaluate_pressure(
            t, s.rho_mol_m3, x, M, SIGMA, EPSILON, KIJ
        ).Ares_J_mol / (R * t)
        daT = derivative5(at, T, 1.0e-3 * T)
        expected_H = R * T * (-T * daT + s.Z - 1.0)
        @test isapprox(s.Hres_J_mol, expected_H; rtol=1.0e-6, atol=1.0e-5)

        # Independent derivative of dimensional Helmholtz energy at fixed
        # density gives the same-T,density residual entropy directly.
        dimensional_A(t) = evaluate_pressure(
            t, s.rho_mol_m3, x, M, SIGMA, EPSILON, KIJ
        ).Ares_J_mol
        expected_S = -derivative5(dimensional_A, T, 1.0e-3 * T)
        @test isapprox(s.Sres_J_mol_K, expected_S;
                       rtol=1.0e-6, atol=1.0e-7)
        @test isapprox(s.Sres_TP_J_mol_K, expected_S + R * log(s.Z);
                       rtol=1.0e-6, atol=1.0e-7)
    end
end

@testset "Component order and pure limits" begin
    T, P = 350.0, 3.0e6
    x = [0.25, 0.75]
    k = [0.0 0.035; 0.035 0.0]
    a = evaluate_state(T, P, x, M, SIGMA, EPSILON, MASS, k, "stable")
    rev = [2, 1]
    b = evaluate_state(T, P, x[rev], M[rev], SIGMA[rev], EPSILON[rev],
                       MASS[rev], k[rev, rev], "stable")
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-8)
        @test isapprox(a.Ares_J_mol, b.Ares_J_mol; rtol=1.0e-9)
        @test isapprox(a.lnphi, b.lnphi[rev]; rtol=1.0e-8, atol=1.0e-9)
    end

    pure = evaluate_state(300.0, 1.0e6, [1.0], M[1:1],
        SIGMA[1:1], EPSILON[1:1], MASS[1:1], zeros(1, 1), "stable")
    endpoint = evaluate_state(300.0, 1.0e6, [1.0, 0.0],
        M, SIGMA, EPSILON, MASS, KIJ, "stable")
    @test pure.converged && endpoint.converged
    if pure.converged && endpoint.converged
        @test isapprox(pure.rho_mol_m3, endpoint.rho_mol_m3; rtol=1.0e-9)
        @test isapprox(pure.lnphi[1], endpoint.lnphi[1]; atol=1.0e-9)
        @test isapprox(pure.Gres_J_mol / (R * 300.0),
                       pure.lnphi[1]; atol=1.0e-10)
    end

    duplicate = evaluate_state(300.0, 1.0e6, [0.3, 0.7],
        [M[1], M[1]], [SIGMA[1], SIGMA[1]], [EPSILON[1], EPSILON[1]],
        [MASS[1], MASS[1]], zeros(2, 2), "stable")
    @test duplicate.converged
    if pure.converged && duplicate.converged
        @test isapprox(pure.rho_mol_m3, duplicate.rho_mol_m3; rtol=1.0e-8)
        @test isapprox(duplicate.lnphi[1], pure.lnphi[1]; atol=1.0e-9)
        @test isapprox(duplicate.lnphi[2], pure.lnphi[1]; atol=1.0e-9)
    end
end

@testset "Pure and binary coexistence" begin
    T = 150.0
    sat = bubble_point(T, [1.0, 0.0], M, SIGMA, EPSILON, MASS, KIJ)
    @test sat.converged
    if sat.converged
        @test sat.y_vapor == [1.0, 0.0]
        @test sat.rho_liquid_mol_m3 > sat.rho_vapor_mol_m3
        l = evaluate_state(T, sat.P_Pa, [1.0, 0.0],
            M, SIGMA, EPSILON, MASS, KIJ, "liquid")
        v = evaluate_state(T, sat.P_Pa, [1.0, 0.0],
            M, SIGMA, EPSILON, MASS, KIJ, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            @test abs(l.lnphi[1] - v.lnphi[1]) < 1.0e-7
        end
    end

    mm = [2.0020, 3.0576]
    ss = [3.6184, 3.7983]
    ee = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    xx = [0.5, 0.5]
    Tb = 298.15
    b = bubble_point(Tb, xx, mm, ss, ee, mass, zeros(2, 2))
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test all(z -> 0.0 <= z <= 1.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        pl = evaluate_pressure(Tb, b.rho_liquid_mol_m3, xx, mm, ss, ee, zeros(2, 2))
        pv = evaluate_pressure(Tb, b.rho_vapor_mol_m3, b.y_vapor, mm, ss, ee, zeros(2, 2))
        @test pl.converged && pv.converged
        @test isapprox(pl.P_Pa, b.P_Pa; rtol=1.0e-7)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol=1.0e-7)
        l = evaluate_state(Tb, b.P_Pa, xx, mm, ss, ee, mass, zeros(2, 2), "liquid")
        v = evaluate_state(Tb, b.P_Pa, b.y_vapor, mm, ss, ee, mass, zeros(2, 2), "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            @test maximum(abs.(log.(xx) + l.lnphi -
                               log.(b.y_vapor) - v.lnphi)) < 1.0e-6
        end
    end

    supercritical = bubble_point(
        500.0, [1.0], [1.0], [3.7039], [150.03], [16.0425], zeros(1, 1))
    @test !supercritical.converged
end