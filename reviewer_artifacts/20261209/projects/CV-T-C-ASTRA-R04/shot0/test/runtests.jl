using Test
using TitanPCSAFT

include("public_reference.jl")

function parameters(names, x1, k)
    components = [getproperty(COMPONENTS, name) for name in names]
    n = length(components)
    x = n == 1 ? [1.0] : [x1, 1 - x1]
    m = [c.m for c in components]
    sigma = [c.sigma for c in components]
    epsilon = [c.epsilon for c in components]
    mass = [c.mass for c in components]
    kij = n == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
    return x, m, sigma, epsilon, mass, kij
end

@testset "Frozen public reference states" begin
    for (index, row) in enumerate(PUBLIC_ROWS)
        names, T, P, x1, k, rho, Z, A, H, S = row
        x, m, sigma, epsilon, mass, kij = parameters(names, x1, k)
        @testset "public row $index" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test s.converged
            # The reference is rounded and originates from an independent
            # implementation. These tolerances allow its reported precision.
            @test isapprox(s.rho_mol_m3, rho; rtol=1.0e-3, atol=0.02)
            @test isapprox(s.Z, Z; rtol=1.0e-3, atol=6.0e-5)
            @test isapprox(s.Ares_J_mol, A; rtol=3.0e-3, atol=0.15)
            @test isapprox(s.Hres_J_mol, H; rtol=3.0e-3, atol=0.20)
            @test isapprox(s.Sres_J_mol_K, S; rtol=3.0e-3, atol=0.003)
            p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
            @test p.converged
            @test isapprox(p.P_Pa, P; rtol=2.0e-8)
            @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T);
                           atol=2.0e-11)
        end
    end
end

@testset "Hard-sphere and dilute limits" begin
    T = 300.0
    sigma = [3.5]
    eta = 0.27
    d = 0.88 * sigma[1]
    rho = 6 * eta / (pi * AVOGADRO * 1.0e-30 * d^3)
    result = evaluate_pressure(T, rho, [1.0], [1.0], sigma, [0.0], zeros(1, 1))
    Z = (1 + eta + eta^2 - eta^3) / (1 - eta)^3
    a = (4 * eta - 3 * eta^2) / (1 - eta)^2
    @test result.converged
    @test isapprox(result.Z, Z; rtol=2.0e-14)
    @test isapprox(result.Ares_J_mol, R * T * a; rtol=2.0e-14)
    zero_state = evaluate_pressure(T, 0.0, [1.0], [1.0], sigma,
                                   [150.0], zeros(1, 1))
    @test zero_state.P_Pa == 0
    @test zero_state.Z == 1
    @test zero_state.Ares_J_mol == 0
    dilute = evaluate_state(T, 1.0e-2, [1.0], [1.0], sigma,
                            [150.0], [16.0], zeros(1, 1), "vapor")
    @test dilute.converged
    @test abs(dilute.Z - 1) < 1.0e-8
    @test abs(dilute.lnphi[1]) < 1.0e-8
end

@testset "Thermodynamic derivatives and permutation" begin
    x, m, sigma, epsilon, mass, kij = parameters((:N2, :CH4), 0.37, 0.03)
    T, P = 300.0, 5.0e6
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    rho = s.rho_mol_m3
    hT = 0.01
    am = evaluate_pressure(T - hT, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    ap = evaluate_pressure(T + hT, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    derivative = (ap - am) / (2 * hT)
    @test isapprox(s.Sres_J_mol_K, -derivative; rtol=2.0e-6, atol=1.0e-8)
    @test isapprox(s.Hres_J_mol,
                   s.Ares_J_mol - T * derivative + R * T * (s.Z - 1);
                   rtol=2.0e-6)
    @test isapprox(s.Sres_PT_J_mol_K,
                   (s.Hres_J_mol - s.Gres_J_mol) / T; atol=2.0e-12)
    hr = rho * 1.0e-5
    arminus = evaluate_pressure(T, rho - hr, x, m, sigma, epsilon, kij).Ares_J_mol
    arplus = evaluate_pressure(T, rho + hr, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(s.Z - 1, rho * (arplus - arminus) / (2 * hr * R * T);
                   rtol=2.0e-7, atol=1.0e-9)

    # Differentiate total residual Helmholtz energy at fixed V and T.
    for i in 1:2
        h = 1.0e-5
        nm, np = copy(x), copy(x)
        nm[i] -= h
        np[i] += h
        Nm, Np = sum(nm), sum(np)
        Am = Nm * evaluate_pressure(T, rho * Nm, nm ./ Nm,
                                     m, sigma, epsilon, kij).Ares_J_mol
        Ap = Np * evaluate_pressure(T, rho * Np, np ./ Np,
                                     m, sigma, epsilon, kij).Ares_J_mol
        @test isapprox((Ap - Am) / (2 * h * R * T), s.mu_res_over_RT[i];
                       rtol=2.0e-7, atol=1.0e-8)
    end

    order = [2, 1]
    reversed = evaluate_state(T, P, x[order], m[order], sigma[order],
                              epsilon[order], mass[order], kij[order, order], "stable")
    @test isapprox(reversed.rho_mol_m3, rho; rtol=1.0e-10)
    @test isapprox(reversed.Hres_J_mol, s.Hres_J_mol; rtol=1.0e-10)
    @test isapprox(reversed.lnphi, s.lnphi[order]; rtol=1.0e-10, atol=1.0e-11)
end

@testset "Titan phase branches and bubble equilibrium" begin
    x, m, sigma, epsilon, mass, kij = parameters((:N2, :CH4), 0.2, 0.03)
    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "vapor")
    @test liquid.converged && vapor.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3

    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test all(v -> 0 < v < 1, b.y_vapor)
        pl = evaluate_pressure(110.0, b.rho_liquid_mol_m3,
                               x, m, sigma, epsilon, kij)
        pv = evaluate_pressure(110.0, b.rho_vapor_mol_m3,
                               b.y_vapor, m, sigma, epsilon, kij)
        @test isapprox(pl.P_Pa, b.P_Pa; rtol=2.0e-8)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol=2.0e-8)
        sl = evaluate_state(110.0, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        sv = evaluate_state(110.0, b.P_Pa, b.y_vapor,
                            m, sigma, epsilon, mass, kij, "vapor")
        @test maximum(abs.(log.(x) .+ sl.lnphi .-
                            log.(b.y_vapor) .- sv.lnphi)) < 5.0e-7
    end

    pure = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, mass, kij)
    @test pure.converged
    if pure.converged
        @test pure.y_vapor == [0.0, 1.0]
        @test pure.rho_liquid_mol_m3 > pure.rho_vapor_mol_m3
    end
end

@testset "Input rejection" begin
    x, m, sigma, epsilon, mass, kij = parameters((:N2, :CH4), 0.2, 0.03)
    @test_throws ArgumentError evaluate_state(0.0, 1e5, x, m, sigma,
                                              epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, sigma,
                                              epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.2, 0.2], m,
                                              sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [-0.2, 1.2], m,
                                              sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, sigma,
                                              epsilon, mass, [0.0 0.1; 0.0 0.0],
                                              "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, [1.0], sigma,
                                              epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, sigma,
                                              epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m,
                                                 sigma, epsilon, kij)
    @test_throws DomainError evaluate_pressure(300.0, 1.0e9, x, m,
                                               sigma, epsilon, kij)
end