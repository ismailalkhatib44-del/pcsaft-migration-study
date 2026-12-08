using Test
using PCSAFT

const RGAS = PCSAFT.R

@testset "Validation and limiting behavior" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    M = [16.0425]
    K = zeros(1, 1)

    @test_throws ArgumentError evaluate_pressure(-1.0, 1.0, [1.0], m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.8], m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], m, [3.0, 4.0], epsilon, K)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, sigma, epsilon, M, K, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m, sigma, epsilon, M, K, "solid")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.5, 0.5], [1.0, 2.0], [3.5, 3.7],
        [150.0, 200.0], [0.0 0.1; 0.2 0.0],
    )

    zero_state = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, K)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1.0e-7, [1.0], m, sigma, epsilon, K)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
    @test isapprox(dilute.P_Pa, 1.0e-7 * RGAS * 300.0; rtol=1.0e-8)
end

@testset "Thermodynamic identities and independent differences" begin
    T, P = 300.0, 2.0e6
    x = [0.4, 0.6]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    M = [28.0134, 16.0425]
    K = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(T, P, x, m, sigma, epsilon, M, K, "stable")
    @test s.converged

    if s.converged
        rho = s.rho_mol_m3
        fixed = evaluate_pressure(T, rho, x, m, sigma, epsilon, K)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=1.0e-8)
        @test isapprox(s.Z, P / (rho * RGAS * T); rtol=1.0e-8)
        @test isapprox(s.rho_mass_kg_m3, rho * sum(x .* M) / 1000.0; rtol=1.0e-12)

        @test isapprox(
            s.Gres_J_mol,
            s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
            rtol=1.0e-10, atol=1.0e-8,
        )
        @test isapprox(
            s.Sres_TP_J_mol_K,
            s.Sres_J_mol_K + RGAS * log(s.Z);
            rtol=1.0e-12, atol=1.0e-12,
        )
        @test isapprox(
            sum(x .* s.lnphi),
            s.Gres_J_mol / (RGAS * T);
            rtol=1.0e-10, atol=1.0e-10,
        )

        dr = rho * 1.0e-4
        ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, K).Ares_J_mol / (RGAS * T)
        am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, K).Ares_J_mol / (RGAS * T)
        @test isapprox(s.Z, 1.0 + rho * (ap - am) / (2.0 * dr); rtol=2.0e-7)

        dT = 0.003
        atp = evaluate_pressure(T + dT, rho, x, m, sigma, epsilon, K).Ares_J_mol /
              (RGAS * (T + dT))
        atm = evaluate_pressure(T - dT, rho, x, m, sigma, epsilon, K).Ares_J_mol /
              (RGAS * (T - dT))
        hfd = RGAS * T * (-T * (atp - atm) / (2.0 * dT) + s.Z - 1.0)
        @test isapprox(s.Hres_J_mol, hfd; rtol=3.0e-6, atol=1.0e-5)

        # Differentiate total residual Helmholtz energy with respect to one
        # mole number, keeping volume and the other mole number fixed.
        dn = 1.0e-5
        for k in 1:2
            np = copy(x)
            nm = copy(x)
            np[k] += dn
            nm[k] -= dn
            Nt_p, Nt_m = sum(np), sum(nm)
            ep = evaluate_pressure(T, rho * Nt_p, np ./ Nt_p, m, sigma, epsilon, K)
            em = evaluate_pressure(T, rho * Nt_m, nm ./ Nt_m, m, sigma, epsilon, K)
            mu = (Nt_p * ep.Ares_J_mol - Nt_m * em.Ares_J_mol) /
                 (2.0 * dn * RGAS * T)
            @test isapprox(s.lnphi[k], mu - log(s.Z); rtol=2.0e-6, atol=2.0e-8)
        end

        rev = [2, 1]
        sr = evaluate_state(T, P, x[rev], m[rev], sigma[rev], epsilon[rev],
                            M[rev], K[rev, rev], "stable")
        @test sr.converged
        if sr.converged
            @test isapprox(sr.rho_mol_m3, s.rho_mol_m3; rtol=1.0e-10)
            @test isapprox(sr.lnphi, s.lnphi[rev]; rtol=1.0e-9, atol=1.0e-10)
        end
    end

    pure = evaluate_state(T, P, [1.0], m[1:1], sigma[1:1], epsilon[1:1],
                          M[1:1], zeros(1, 1), "stable")
    endpoint = evaluate_state(T, P, [1.0, 0.0], m, sigma, epsilon, M, K, "stable")
    @test pure.converged && endpoint.converged
    if pure.converged && endpoint.converged
        @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-10)
        @test isapprox(endpoint.Ares_J_mol, pure.Ares_J_mol; rtol=1.0e-10)
        @test isapprox(endpoint.lnphi[1], pure.lnphi[1]; rtol=1.0e-9, atol=1.0e-10)
    end
end

@testset "Supplied rounded public reference" begin
    # Names and reference values occur only in this validation code.
    parameters = Dict(
        "N2" => (M=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
        "CH4" => (M=16.0425, m=1.0, sigma=3.7039, epsilon=150.03),
        "propane" => (M=44.0956, m=2.0020, sigma=3.6184, epsilon=208.11),
        "n-hexane" => (M=86.1754, m=3.0576, sigma=3.7983, epsilon=236.77),
    )
    rows = filter(line -> !isempty(strip(line)),
                  readlines(joinpath(@__DIR__, "public_reference.csv")))
    for row in rows[2:end]
        fields = split(strip(row), ','; keepempty=true)
        @testset "$(fields[1])" begin
            names = isempty(fields[6]) ? [fields[5]] : [fields[5], fields[6]]
            pars = [parameters[name] for name in names]
            n = length(pars)
            T = parse(Float64, fields[2]) + 273.15
            P = parse(Float64, fields[3]) * 1.0e5
            x1 = parse(Float64, fields[4])
            x = n == 1 ? [1.0] : [x1, 1.0 - x1]
            K = zeros(n, n)
            if n == 2
                K[1, 2] = K[2, 1] = parse(Float64, fields[7])
            end
            s = evaluate_state(
                T, P, x, [p.m for p in pars], [p.sigma for p in pars],
                [p.epsilon for p in pars], [p.M for p in pars], K, "stable",
            )
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, parse(Float64, fields[8]); rtol=5.0e-5, atol=0.05)
                @test isapprox(s.Z, parse(Float64, fields[9]); rtol=1.0e-4, atol=6.0e-5)
                @test isapprox(s.Ares_J_mol, parse(Float64, fields[10]); rtol=3.0e-4, atol=0.08)
                @test isapprox(s.Hres_J_mol, parse(Float64, fields[11]); rtol=3.0e-4, atol=0.25)
                @test isapprox(s.Sres_J_mol_K, parse(Float64, fields[12]); rtol=1.0e-3, atol=0.003)
            end
        end
    end
end

@testset "Bubble points and phase closure" begin
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    M = [44.0956, 86.1754]
    K = zeros(2, 2)

    T = 330.0
    x = [0.5, 0.5]
    bubble = bubble_point(T, x, m, sigma, epsilon, M, K)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        sl = evaluate_state(T, bubble.P_Pa, x, m, sigma, epsilon, M, K, "liquid")
        sv = evaluate_state(T, bubble.P_Pa, bubble.y_vapor, m, sigma, epsilon, M, K, "vapor")
        @test sl.converged && sv.converged
        if sl.converged && sv.converged
            residual = log.(x) .+ sl.lnphi .- log.(bubble.y_vapor) .- sv.lnphi
            @test maximum(abs, residual) < 1.0e-6
            @test isapprox(sl.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1.0e-7)
            @test isapprox(sv.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1.0e-7)
        end
    end

    sat = bubble_point(280.0, [1.0, 0.0], m, sigma, epsilon, M, K)
    @test sat.converged
    if sat.converged
        @test sat.y_vapor == [1.0, 0.0]
        sl = evaluate_state(280.0, sat.P_Pa, [1.0], m[1:1], sigma[1:1],
                            epsilon[1:1], M[1:1], zeros(1, 1), "liquid")
        sv = evaluate_state(280.0, sat.P_Pa, [1.0], m[1:1], sigma[1:1],
                            epsilon[1:1], M[1:1], zeros(1, 1), "vapor")
        @test sl.converged && sv.converged
        if sl.converged && sv.converged
            @test abs(sl.lnphi[1] - sv.lnphi[1]) < 1.0e-6
            @test sl.rho_mol_m3 > sv.rho_mol_m3
        end
    end

    # Above the active pure component's critical region, an endpoint must
    # not be accepted as a collapsed two-phase state.
    absent = bubble_point(1000.0, [1.0, 0.0], m, sigma, epsilon, M, K)
    @test !absent.converged
end