using Test
using PCSAFT
using LinearAlgebra: dot

include(joinpath(@__DIR__, "..", "examples", "validate_public.jl"))

@testset "Supplied public homogeneous states" begin
    for row in public_rows()
        s = evaluate_state(
            row.T, row.P, row.x, row.m, row.sigma, row.epsilon,
            row.mass, row.kij, "stable",
        )
        @test s.converged
        if s.converged
            # Allow rounding and small differences in constants used by the
            # public implementation.
            @test isapprox(s.rho_mol_m3, row.rho; rtol=2.0e-3, atol=0.02)
            @test isapprox(s.Z, row.Z; rtol=2.0e-3, atol=6.0e-5)
            @test isapprox(s.Ares_J_mol, row.A; rtol=5.0e-3, atol=0.25)
            @test isapprox(s.Hres_J_mol, row.H; rtol=1.0e-2, atol=2.0)
            @test abs(s.Sres_J_mol_K - row.S) <=
                  0.005 + 0.005 * abs(row.S)
            p = evaluate_pressure(
                row.T, s.rho_mol_m3, row.x, row.m,
                row.sigma, row.epsilon, row.kij,
            )
            @test p.converged
            @test isapprox(p.P_Pa, row.P; rtol=1.0e-8)
            @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol=1.0e-10, atol=1.0e-8)
            @test isapprox(
                s.Sres_TP_J_mol_K,
                s.Sres_J_mol_K + PCSAFT.R * log(s.Z);
                rtol=1.0e-12, atol=1.0e-12,
            )
            @test isapprox(
                s.Hres_J_mol - row.T * s.Sres_TP_J_mol_K,
                s.Gres_J_mol; rtol=1.0e-11, atol=1.0e-8,
            )
            @test isapprox(
                s.Hres_J_mol - row.T * s.Sres_J_mol_K,
                s.Ares_J_mol + PCSAFT.R * row.T * (s.Z - 1.0);
                rtol=1.0e-11, atol=1.0e-8,
            )
            @test isapprox(
                dot(row.x, s.lnphi),
                s.Gres_J_mol / (PCSAFT.R * row.T);
                rtol=1.0e-10, atol=1.0e-11,
            )
        end
    end
end

@testset "Dilute limits and validation" begin
    m, sigma, epsilon = [1.0], [3.7039], [150.03]
    k = zeros(1, 1)
    zero_density = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, k)
    @test zero_density.converged
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0
    dilute = evaluate_pressure(300.0, 1.0e-6, [1.0], m, sigma, epsilon, k)
    @test dilute.converged
    @test isapprox(dilute.P_Pa, PCSAFT.R * 300.0 * 1.0e-6; rtol=1.0e-7)
    @test abs(dilute.Z - 1.0) < 1.0e-7
    @test_throws ArgumentError evaluate_pressure(
        0.0, 1.0, [1.0], m, sigma, epsilon, k,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], m, sigma, epsilon, k,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5], m, sigma, epsilon, k,
    )
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 1.0, [1.0], m, [3.7, 3.8], epsilon, k,
    )
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [1.0], m, sigma, epsilon, [16.0425], k, "stable",
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [1.0], m, sigma, epsilon, [16.0425], k, "unknown",
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5, 0.5], [1.0, 2.0],
        [3.7, 3.6], [150.0, 208.0], [0.0 0.1; 0.2 0.0],
    )
    @test_throws DomainError evaluate_pressure(
        300.0, 1.0e8, [1.0], m, sigma, epsilon, k,
    )
end

@testset "Permutation and absent components" begin
    T, P = 298.15, 8.0e6
    x = [0.25, 0.75]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    k = [0.0 0.03; 0.03 0.0]
    a = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    permutation = [2, 1]
    b = evaluate_state(
        T, P, x[permutation], m[permutation], sigma[permutation],
        epsilon[permutation], mass[permutation],
        k[permutation, permutation], "stable",
    )
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-9)
        @test isapprox(a.Hres_J_mol, b.Hres_J_mol; rtol=1.0e-9)
        @test isapprox(a.Sres_J_mol_K, b.Sres_J_mol_K; rtol=1.0e-9)
        @test isapprox(a.lnphi, b.lnphi[permutation]; rtol=1.0e-9, atol=1.0e-11)
        @test isapprox(
            a.rho_mass_kg_m3,
            a.rho_mol_m3 * dot(x, mass) / 1000.0; rtol=1.0e-12,
        )
    end
    absent = evaluate_state(
        T, P, [1.0, 0.0], m, sigma, epsilon, mass, k, "stable",
    )
    pure = evaluate_state(
        T, P, [1.0], m[1:1], sigma[1:1],
        epsilon[1:1], mass[1:1], zeros(1, 1), "stable",
    )
    @test absent.converged && pure.converged
    if absent.converged && pure.converged
        @test isapprox(absent.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-9)
        @test isapprox(absent.Sres_J_mol_K, pure.Sres_J_mol_K; atol=1.0e-10)
        @test isapprox(absent.lnphi[1], pure.lnphi[1]; atol=1.0e-10)
        @test all(isfinite, absent.lnphi)
    end
end

@testset "Thermodynamic numerical derivatives" begin
    T, P = 423.15, 8.0e6
    x = [0.35, 0.65]
    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    k = zeros(2, 2)
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        dr = rho * 1.0e-4
        plus = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, k)
        minus = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, k)
        inferred_Z = 1.0 + rho *
            (plus.Ares_J_mol - minus.Ares_J_mol) /
            (2.0 * dr * PCSAFT.R * T)
        @test isapprox(s.Z, inferred_Z; rtol=2.0e-6, atol=1.0e-8)
        dt = T * 1.0e-4
        hot = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, k)
        cold = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, k)
        dAdT = (hot.Ares_J_mol - cold.Ares_J_mol) / (2.0 * dt)
        inferred_H = s.Ares_J_mol - T * dAdT +
                     PCSAFT.R * T * (s.Z - 1.0)
        @test isapprox(s.Hres_J_mol, inferred_H; rtol=2.0e-5, atol=1.0e-3)
        @test isapprox(s.Sres_J_mol_K, -dAdT; rtol=2.0e-5, atol=1.0e-5)
        @test isapprox(
            s.Sres_TP_J_mol_K, -dAdT + PCSAFT.R * log(s.Z);
            rtol=2.0e-5, atol=1.0e-5,
        )
    end
end

@testset "Pure saturation and binary bubble point" begin
    T = 300.0
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    k = zeros(2, 2)
    pure = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, mass, k)
    @test pure.converged
    if pure.converged
        @test pure.P_Pa > 0.0
        @test pure.y_vapor == [1.0, 0.0]
        @test pure.rho_liquid_mol_m3 > pure.rho_vapor_mol_m3
        l = evaluate_state(T, pure.P_Pa, [1.0, 0.0],
                           m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(T, pure.P_Pa, [1.0, 0.0],
                           m, sigma, epsilon, mass, k, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            @test abs(l.lnphi[1] - v.lnphi[1]) < 1.0e-7
        end
    end
    x = [0.5, 0.5]
    bubble = bubble_point(T, x, m, sigma, epsilon, mass, k)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test all(a -> a > 0.0, bubble.y_vapor)
        l = evaluate_state(T, bubble.P_Pa, x,
                           m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(T, bubble.P_Pa, bubble.y_vapor,
                           m, sigma, epsilon, mass, k, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            residual = log.(x) .+ l.lnphi .-
                       log.(bubble.y_vapor) .- v.lnphi
            @test maximum(abs.(residual)) < 1.0e-6
            @test isapprox(l.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=2.0e-6)
            @test isapprox(v.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=2.0e-6)
        end
    end
    supercritical = bubble_point(
        500.0, [1.0], [1.0], [3.7039], [150.03],
        [16.0425], zeros(1, 1),
    )
    @test !supercritical.converged
end