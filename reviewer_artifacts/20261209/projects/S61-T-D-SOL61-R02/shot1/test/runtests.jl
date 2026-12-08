using Test
using TitanPCSAFT

const M = [1.2414, 1.0]
const SIGMA = [3.2992, 3.7039]
const EPSILON = [89.223, 150.030]
const MASS = [28.0134, 16.0425]
const KIJ = [0.0 0.03; 0.03 0.0]

@testset "Validation" begin
    @test_throws ArgumentError evaluate_pressure(
        0.0, 100.0, [0.5, 0.5], M, SIGMA, EPSILON, KIJ)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [0.5, 0.5], M, SIGMA, EPSILON, KIJ)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [-0.1, 1.1], M, SIGMA, EPSILON, KIJ)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.2, 0.7], M, SIGMA, EPSILON, KIJ)
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0], SIGMA, EPSILON, KIJ)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], M, SIGMA, EPSILON,
        [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, [0.5, 0.5], M, SIGMA, EPSILON, MASS, KIJ, "solid")
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [0.5, 0.5], M, SIGMA, EPSILON, MASS, KIJ, "stable")
end

@testset "Dilute limit and component ordering" begin
    x = [0.3, 0.7]
    dilute = evaluate_pressure(300.0, 1.0e-7, x, M, SIGMA, EPSILON, KIJ)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-9)
    @test abs(dilute.Ares_J_mol) < 1.0e-6

    p1 = evaluate_pressure(300.0, 1200.0, x, M, SIGMA, EPSILON, KIJ)
    p2 = evaluate_pressure(300.0, 1200.0, reverse(x), reverse(M),
                          reverse(SIGMA), reverse(EPSILON), KIJ[[2,1], [2,1]])
    @test p1.converged && p2.converged
    @test isapprox(p1.P_Pa, p2.P_Pa; rtol=1.0e-12)
    @test isapprox(p1.Ares_J_mol, p2.Ares_J_mol; rtol=1.0e-12)

    pure = evaluate_pressure(300.0, 1200.0, [1.0], M[1:1],
                             SIGMA[1:1], EPSILON[1:1], zeros(1, 1))
    endpoint = evaluate_pressure(300.0, 1200.0, [1.0, 0.0],
                                 M, SIGMA, EPSILON, KIJ)
    @test isapprox(pure.P_Pa, endpoint.P_Pa; rtol=1.0e-12)
    @test isapprox(pure.Ares_J_mol, endpoint.Ares_J_mol; rtol=1.0e-12)
end

@testset "Independent thermodynamic derivative checks" begin
    T = 300.0
    rho = 1200.0
    x = [0.3, 0.7]
    point = evaluate_pressure(T, rho, x, M, SIGMA, EPSILON, KIJ)
    drho = rho * 1.0e-5
    plus = evaluate_pressure(T, rho + drho, x, M, SIGMA, EPSILON, KIJ)
    minus = evaluate_pressure(T, rho - drho, x, M, SIGMA, EPSILON, KIJ)
    da_drho = (plus.Ares_J_mol - minus.Ares_J_mol) /
              (2.0 * drho * TitanPCSAFT.R * T)
    @test isapprox(point.Z, 1.0 + rho * da_drho; rtol=1.0e-7)

    state = evaluate_state(T, point.P_Pa, x, M, SIGMA, EPSILON,
                           MASS, KIJ, "stable")
    @test state.converged
    @test isapprox(state.rho_mol_m3, rho; rtol=1.0e-8)
    dT = 1.0e-3
    ap = evaluate_pressure(T + dT, rho, x, M, SIGMA, EPSILON, KIJ)
    am = evaluate_pressure(T - dT, rho, x, M, SIGMA, EPSILON, KIJ)
    dA_dT = (ap.Ares_J_mol - am.Ares_J_mol) / (2.0 * dT)
    expected_h = point.Ares_J_mol - T * dA_dT +
                 TitanPCSAFT.R * T * (point.Z - 1.0)
    @test isapprox(state.Hres_J_mol, expected_h; rtol=2.0e-7, atol=1.0e-5)

    # Same-T,density residual entropy is minus the temperature derivative
    # of dimensional residual Helmholtz energy at fixed density.
    @test isapprox(state.Sres_J_mol_K, -dA_dT;
                   rtol=2.0e-7, atol=1.0e-7)
    G = point.Ares_J_mol +
        TitanPCSAFT.R * T * (point.Z - 1.0 - log(point.Z))
    @test isapprox(state.Sres_TP_J_mol_K,
                   (state.Hres_J_mol - G) / T; atol=1.0e-10)
    @test isapprox(state.Sres_TP_J_mol_K,
                   state.Sres_J_mol_K + TitanPCSAFT.R * log(state.Z);
                   atol=1.0e-10)

    # Differentiate total residual Helmholtz energy with respect to component
    # amounts at fixed volume, rather than repeating the internal x derivative.
    amounts = rho .* x
    dn = rho * 1.0e-5
    for k in 1:2
        np = copy(amounts)
        nm = copy(amounts)
        np[k] += dn
        nm[k] -= dn
        ntp = sum(np)
        ntm = sum(nm)
        pp = evaluate_pressure(T, ntp, np ./ ntp, M, SIGMA, EPSILON, KIJ)
        pm = evaluate_pressure(T, ntm, nm ./ ntm, M, SIGMA, EPSILON, KIJ)
        mu = (ntp * pp.Ares_J_mol - ntm * pm.Ares_J_mol) / (2.0 * dn)
        @test isapprox(mu, state.mu_res_over_RT[k] * TitanPCSAFT.R * T;
                       rtol=2.0e-6, atol=1.0e-4)
    end
end

@testset "State selection and fugacity permutation" begin
    x = [0.2, 0.8]
    vapor = evaluate_state(90.0, 1.5e5, x, M, SIGMA, EPSILON,
                           MASS, KIJ, "vapor")
    liquid = evaluate_state(90.0, 1.5e5, x, M, SIGMA, EPSILON,
                            MASS, KIJ, "liquid")
    stable = evaluate_state(90.0, 1.5e5, x, M, SIGMA, EPSILON,
                            MASS, KIJ, "stable")
    @test vapor.converged && liquid.converged && stable.converged
    @test liquid.rho_mol_m3 >= vapor.rho_mol_m3
    gv = sum(x .* vapor.lnphi)
    gl = sum(x .* liquid.lnphi)
    gs = sum(x .* stable.lnphi)
    @test gs <= min(gv, gl) + 1.0e-8

    original = evaluate_state(298.15, 8.0e6, [0.25, 0.75],
                              M, SIGMA, EPSILON, MASS, KIJ, "stable")
    permuted = evaluate_state(298.15, 8.0e6, [0.75, 0.25],
                              reverse(M), reverse(SIGMA), reverse(EPSILON),
                              reverse(MASS), KIJ[[2,1], [2,1]], "stable")
    @test original.converged && permuted.converged
    @test isapprox(original.rho_mol_m3, permuted.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(original.lnphi, reverse(permuted.lnphi); rtol=1.0e-9)
end

@testset "Bubble points and pure endpoint" begin
    x = [0.2, 0.8]
    bubble = bubble_point(110.0, x, M, SIGMA, EPSILON, MASS, KIJ)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(110.0, bubble.P_Pa, x, M, SIGMA, EPSILON,
                           MASS, KIJ, "liquid")
        v = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                           M, SIGMA, EPSILON, MASS, KIJ, "vapor")
        @test l.converged && v.converged
        residual = log.(x) .+ l.lnphi .- log.(bubble.y_vapor) .- v.lnphi
        @test maximum(abs.(residual)) < 1.0e-6
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], M, SIGMA, EPSILON, MASS, KIJ)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        l = evaluate_state(110.0, endpoint.P_Pa, [0.0, 1.0],
                           M, SIGMA, EPSILON, MASS, KIJ, "liquid")
        v = evaluate_state(110.0, endpoint.P_Pa, [0.0, 1.0],
                           M, SIGMA, EPSILON, MASS, KIJ, "vapor")
        @test abs(l.lnphi[2] - v.lnphi[2]) < 1.0e-6
    end
end

include("public_comparison.jl")