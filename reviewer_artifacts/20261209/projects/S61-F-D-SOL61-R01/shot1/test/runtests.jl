using Test
using PCSAFT

include("reference.jl")

@testset "Frozen public density and energy references" begin
    for row in PUBLIC_ROWS
        id, T, P = row[1], row[2], row[3]
        x, m, sigma, epsilon, mass, kij = row_parameters(row)
        @testset "$id" begin
            a = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test a.converged
            if a.converged
                # References contain rounded displays and use frozen constants.
                @test isapprox(a.rho_mol_m3, row[8]; rtol=3e-4, atol=0.03)
                @test isapprox(a.Z, row[9]; atol=8e-5)
                @test isapprox(a.Ares_J_mol, row[10]; rtol=5e-4, atol=0.05)
                @test isapprox(a.Hres_J_mol, row[11]; rtol=5e-4, atol=0.15)
                @test isapprox(a.Sres_J_mol_K, row[12]; rtol=5e-4, atol=0.005)
                @test isapprox(a.Z, P / (R * T * a.rho_mol_m3); rtol=1e-12)

                fixed = evaluate_pressure(T, a.rho_mol_m3, x, m, sigma,
                                          epsilon, kij)
                @test fixed.converged
                @test isapprox(fixed.P_Pa, P; rtol=1e-8, atol=1e-3)
                @test isapprox(fixed.Ares_J_mol, a.Ares_J_mol; rtol=1e-12)
                @test isapprox(a.Sres_TP_J_mol_K,
                               a.Sres_J_mol_K + R * log(a.Z);
                               rtol=1e-12, atol=1e-12)
                @test isapprox(a.Gres_J_mol,
                               a.Hres_J_mol - T * a.Sres_TP_J_mol_K;
                               rtol=1e-10, atol=1e-8)
                @test isapprox(a.Hres_J_mol - T * a.Sres_J_mol_K,
                               a.Ares_J_mol + R * T * (a.Z - 1.0);
                               rtol=1e-10, atol=1e-8)
                @test isapprox(sum(x .* a.lnphi), a.Gres_J_mol / (R * T);
                               rtol=1e-8, atol=1e-8)
                if length(x) == 2
                    rev = [2, 1]
                    b = evaluate_state(T, P, x[rev], m[rev], sigma[rev],
                                       epsilon[rev], mass[rev], kij[rev, rev],
                                       "stable")
                    @test b.converged
                    if b.converged
                        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-8)
                        @test isapprox(a.Hres_J_mol, b.Hres_J_mol; rtol=1e-8)
                        @test isapprox(a.Sres_J_mol_K, b.Sres_J_mol_K; rtol=1e-8)
                        @test isapprox(a.lnphi, b.lnphi[rev]; rtol=1e-8, atol=1e-9)
                    end
                end
            end
        end
    end
end

@testset "Limits, independent derivative checks and endpoints" begin
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    k = [0.0 0.03; 0.03 0.0]
    x = [0.4, 0.6]
    T = 298.15

    z = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
    dilute = evaluate_pressure(T, 1e-6, x, m, sigma, epsilon, k)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-8)

    rho = 3500.0
    h = rho * 1e-4
    q = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    qp = evaluate_pressure(T, rho + h, x, m, sigma, epsilon, k)
    qm = evaluate_pressure(T, rho - h, x, m, sigma, epsilon, k)
    numerical_Z = 1.0 + rho * (qp.Ares_J_mol - qm.Ares_J_mol) / (2h * R * T)
    @test isapprox(q.Z, numerical_Z; atol=5e-7)

    dt = T * 1e-4
    tp = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, k)
    tm = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, k)
    da_dT = (tp.Ares_J_mol / (R * (T + dt)) -
             tm.Ares_J_mol / (R * (T - dt))) / (2dt)
    numerical_H = R * T * (-T * da_dT + q.Z - 1.0)
    numerical_S = -(tp.Ares_J_mol - tm.Ares_J_mol) / (2dt)
    st = evaluate_state(T, q.P_Pa, x, m, sigma, epsilon, mass, k, "stable")
    @test st.converged
    if st.converged
        @test isapprox(st.rho_mol_m3, rho; rtol=1e-8)
        @test isapprox(st.Hres_J_mol, numerical_H; rtol=2e-6, atol=1e-3)
        @test isapprox(st.Sres_J_mol_K, numerical_S; rtol=2e-6, atol=1e-5)
        dx = 1e-5
        xp, xm = x + [dx, -dx], x - [dx, -dx]
        ap = evaluate_pressure(T, rho, xp, m, sigma, epsilon, k)
        am = evaluate_pressure(T, rho, xm, m, sigma, epsilon, k)
        numerical_composition_derivative =
            (ap.Ares_J_mol - am.Ares_J_mol) / (2dx * R * T)
        @test isapprox(st.lnphi[1] - st.lnphi[2],
                       numerical_composition_derivative; rtol=2e-6, atol=1e-7)
    end

    endpoint = evaluate_pressure(T, rho, [1.0, 0.0], m, sigma, epsilon, k)
    pure = evaluate_pressure(T, rho, [1.0], m[1:1], sigma[1:1],
                             epsilon[1:1], zeros(1, 1))
    @test isapprox(endpoint.P_Pa, pure.P_Pa; rtol=1e-12)
    @test isapprox(endpoint.Ares_J_mol, pure.Ares_J_mol; rtol=1e-12)
end

@testset "Validation" begin
    args = ([1.0], [1.0], [3.7039], [150.03], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(-1.0, 1.0, args...)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, args...)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0,
                                                 [0.5], args[2:end]...)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, args[1:4]...,
                                              [16.0425], args[5], "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, args[1:4]...,
                                              [16.0425], args[5], "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
                                                 [1.0, 2.0], [3.7, 3.8],
                                                 [150.0, 220.0],
                                                 [0.0 0.1; 0.2 0.0])
    @test_throws DomainError evaluate_pressure(300.0, 1e10, args...)
end

@testset "Pure saturation and binary bubble equilibrium" begin
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    T = 300.0

    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end

    x = [0.5, 0.5]
    b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-12)
        @test all(q -> q > 0.0, b.y_vapor)
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass,
                           kij, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            residual = log.(x) + l.lnphi -
                       log.(b.y_vapor) - v.lnphi
            @test maximum(abs.(residual)) < 2e-6
            @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=3e-6)
            @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=3e-6)
        end
    end
end