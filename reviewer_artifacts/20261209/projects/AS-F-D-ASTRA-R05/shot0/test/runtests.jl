using Test
using PCSAFT

const RGAS = 8.31446261815324
const AVOGADRO = 6.02214076e23

# Frozen study parameters. These are validation fixtures, not an EOS database.
const COMPONENTS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
]

function parameters(indices)
    return ([COMPONENTS[i].m for i in indices],
            [COMPONENTS[i].sigma for i in indices],
            [COMPONENTS[i].epsilon for i in indices],
            [COMPONENTS[i].mass for i in indices])
end

@testset "Public reference states" begin
    rows = readlines(joinpath(@__DIR__, "public_states.csv"))
    for line in rows[2:end]
        isempty(strip(line)) && continue
        c = split(line, ',')
        T = parse(Float64, c[2])
        P = parse(Float64, c[3])
        x1 = parse(Float64, c[4])
        i1 = parse(Int, c[5])
        i2 = parse(Int, c[6])
        k = parse(Float64, c[7])
        indices = i2 == 0 ? [i1] : [i1, i2]
        x = i2 == 0 ? [1.0] : [x1, 1.0 - x1]
        m, sigma, epsilon, masses = parameters(indices)
        kij = i2 == 0 ? zeros(1, 1) : [0.0 k; k 0.0]
        @testset "$(c[1])" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
            @test s.converged
            if s.converged
                # Public results are rounded and use independently chosen
                # physical constants. Tolerances allow those differences.
                @test isapprox(s.rho_mol_m3, parse(Float64, c[8]);
                               rtol=5.0e-4, atol=0.03)
                @test isapprox(s.rho_mass_kg_m3, parse(Float64, c[9]);
                               rtol=5.0e-4, atol=0.015)
                @test isapprox(s.Z, parse(Float64, c[10]);
                               rtol=5.0e-4, atol=1.5e-4)
                @test isapprox(s.Ares_J_mol, parse(Float64, c[11]);
                               rtol=2.0e-3, atol=0.10)
                @test isapprox(s.Hres_J_mol, parse(Float64, c[12]);
                               rtol=2.0e-3, atol=0.15)
                @test isapprox(s.Sres_J_mol_K, parse(Float64, c[13]);
                               rtol=2.0e-3, atol=0.004)
                @test all(isfinite, s.lnphi)
                p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test p.converged
                @test isapprox(p.P_Pa, P; rtol=5.0e-8)
                @test isapprox(P / (s.rho_mol_m3 * RGAS * T), s.Z;
                               rtol=5.0e-8)
                g = s.Ares_J_mol / (RGAS * T) + s.Z - 1.0 - log(s.Z)
                @test isapprox(sum(x .* s.lnphi), g; atol=2.0e-10)
                @test isapprox(s.Sres_TP_J_mol_K,
                               s.Sres_J_mol_K + RGAS * log(s.Z);
                               atol=1.0e-12)
                @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                               RGAS * T * g; atol=1.0e-7)
            end
        end
    end
end

@testset "Zero density and hard-sphere limit" begin
    m, sigma, epsilon, masses = parameters([2])
    p = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, zeros(1, 1))
    @test p.converged
    @test p.P_Pa == 0.0
    @test p.Z == 1.0
    @test p.Ares_J_mol == 0.0

    T = 300.0
    sig = 3.5
    epsK = 1.0e-12
    diameter = sig * (1.0 - 0.12 * exp(-3.0 * epsK / T))
    eta = 0.2
    rho = 6.0 * eta / (pi * AVOGADRO * 1.0e-30 * diameter ^ 3)
    hs = evaluate_pressure(T, rho, [1.0], [1.0], [sig], [epsK], zeros(1, 1))
    expected_Z = (1.0 + eta + eta ^ 2 - eta ^ 3) / (1.0 - eta) ^ 3
    expected_a = eta * (4.0 - 3.0 * eta) / (1.0 - eta) ^ 2
    @test hs.converged
    @test isapprox(hs.Z, expected_Z; atol=2.0e-11)
    @test isapprox(hs.Ares_J_mol / (RGAS * T), expected_a; atol=2.0e-11)

    dilute = evaluate_state(400.0, 1.0, [1.0], m, sigma, epsilon,
                            masses, zeros(1, 1), "vapor")
    @test dilute.converged
    if dilute.converged
        @test abs(dilute.Z - 1.0) < 1.0e-6
        @test abs(dilute.lnphi[1]) < 1.0e-6
    end
end

@testset "Independent finite-difference identities" begin
    T = 350.0
    rho = 800.0
    x = [0.4, 0.6]
    m, sigma, epsilon, masses = parameters([2, 3])
    kij = [0.0 0.017; 0.017 0.0]
    p = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    s = evaluate_state(T, p.P_Pa, x, m, sigma, epsilon, masses, kij, "vapor")
    @test p.converged
    @test s.converged
    if s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=1.0e-8)
        alpha(temp, density, composition) =
            evaluate_pressure(temp, density, composition, m, sigma, epsilon, kij).
            Ares_J_mol / (RGAS * temp)

        dt = 0.01
        at = (alpha(T + dt, rho, x) - alpha(T - dt, rho, x)) / (2.0 * dt)
        href = RGAS * T * (s.Z - 1.0 - T * at)
        @test isapprox(s.Hres_J_mol, href; atol=2.0e-3, rtol=2.0e-7)

        # Differentiate total residual Helmholtz energy with respect to
        # component mole number at fixed T,V and other component amounts.
        dn = 1.0e-5
        for k in 1:2
            np = copy(x)
            nm = copy(x)
            np[k] += dn
            nm[k] -= dn
            ntp = sum(np)
            ntm = sum(nm)
            totalp = ntp * alpha(T, rho * ntp, np ./ ntp)
            totalm = ntm * alpha(T, rho * ntm, nm ./ ntm)
            mu = (totalp - totalm) / (2.0 * dn)
            @test isapprox(mu, s.lnphi[k] + log(s.Z); atol=3.0e-6)
        end
    end
end

@testset "Permutation and pure-component limit" begin
    m, sigma, epsilon, masses = parameters([2, 3])
    x = [0.3, 0.7]
    kij = [0.0 0.023; 0.023 0.0]
    a = evaluate_state(380.0, 3.0e6, x, m, sigma, epsilon, masses, kij, "stable")
    b = evaluate_state(380.0, 3.0e6, reverse(x), reverse(m), reverse(sigma),
                       reverse(epsilon), reverse(masses), kij[[2, 1], [2, 1]],
                       "stable")
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-8)
        @test isapprox(a.Hres_J_mol, b.Hres_J_mol; rtol=1.0e-8, atol=1.0e-7)
        @test isapprox(a.lnphi, reverse(b.lnphi); rtol=1.0e-8, atol=1.0e-9)
    end

    mixed = evaluate_state(300.0, 2.0e6, [1.0, 0.0], m, sigma, epsilon,
                           masses, kij, "stable")
    pure = evaluate_state(300.0, 2.0e6, [1.0], m[1:1], sigma[1:1],
                          epsilon[1:1], masses[1:1], zeros(1, 1), "stable")
    @test mixed.converged && pure.converged
    if mixed.converged && pure.converged
        @test isapprox(mixed.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-8)
        @test isapprox(mixed.lnphi[1], pure.lnphi[1]; atol=1.0e-9)
        @test all(isfinite, mixed.lnphi)
    end
end

function check_coexistence(T, x, m, sigma, epsilon, masses, kij)
    b = bubble_point(T, x, m, sigma, epsilon, masses, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test all(v -> 0.0 <= v <= 1.0, b.y_vapor)
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-12)
        pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x, m, sigma, epsilon, kij)
        pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor,
                               m, sigma, epsilon, kij)
        @test pl.converged && pv.converged
        @test isapprox(pl.P_Pa, b.P_Pa; rtol=2.0e-7, atol=1.0e-5)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol=2.0e-7, atol=1.0e-5)
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, masses, kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon,
                           masses, kij, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            for i in eachindex(x)
                if x[i] > 0.0
                    @test abs(log(x[i]) + l.lnphi[i] -
                              log(b.y_vapor[i]) - v.lnphi[i]) < 3.0e-7
                end
            end
        end
    end
    return b
end

@testset "Coexistence closure" begin
    m, sigma, epsilon, masses = parameters([2, 3])
    endpoint = check_coexistence(150.0, [1.0, 0.0], m, sigma, epsilon,
                                masses, zeros(2, 2))
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end

    m, sigma, epsilon, masses = parameters([3, 4])
    binary = check_coexistence(300.0, [0.5, 0.5], m, sigma, epsilon,
                              masses, zeros(2, 2))
    if binary.converged
        @test binary.rho_liquid_mol_m3 > binary.rho_vapor_mol_m3
        @test binary.y_vapor[1] > 0.5
    end
end

@testset "Input validation and failure reporting" begin
    m, sigma, epsilon, masses = parameters([2])
    @test_throws ArgumentError evaluate_state(0.0, 1.0e5, [1.0], m, sigma,
                                               epsilon, masses, zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, sigma,
                                               epsilon, masses, zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma,
                                                  epsilon, zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.6], m, sigma,
                                                  epsilon, zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [1.0], m, sigma,
                                                  epsilon, ones(1, 1))
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m, sigma,
                                               epsilon, masses, zeros(1, 1), "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0e9, [1.0], m, sigma,
                                                  epsilon, zeros(1, 1))

    m2, s2, e2, M2 = parameters([2, 3])
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5, 0.5],
                                                  m2, s2, e2,
                                                  [0.0 0.01; 0.02 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5, 0.5],
                                                  m2[1:1], s2, e2, zeros(2, 2))

    # A pure methane fluid far above its critical temperature has no
    # distinct vapor-liquid saturation state.
    absent = bubble_point(1000.0, [1.0], m, sigma, epsilon, masses, zeros(1, 1))
    @test !absent.converged
    @test !isempty(absent.message)
end