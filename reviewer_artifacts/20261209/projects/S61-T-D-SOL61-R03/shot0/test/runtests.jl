using Test
using TitanPCSAFT

const COMPONENTS = Dict(
    "N2" => (M=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    "CH4" => (M=16.0425, m=1.0, sigma=3.7039, epsilon=150.030),
    "propane" => (M=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    "n-hexane" => (M=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
)

function parameters(names, interaction=0.0)
    components = [COMPONENTS[name] for name in names]
    n = length(names)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return (
        m=[p.m for p in components],
        sigma=[p.sigma for p in components],
        epsilon=[p.epsilon for p in components],
        M=[p.M for p in components],
        kij=k
    )
end

function state(T, P, x, p, phase="stable")
    return evaluate_state(
        T, P, x, p.m, p.sigma, p.epsilon, p.M, p.kij, phase)
end

function pressure(T, rho, x, p)
    return evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, p.kij)
end

@testset "Supplied public states" begin
    rows = readlines(joinpath(@__DIR__, "public_states.csv"))
    @test length(rows) == 21
    for row in rows[2:end]
        fields = split(row, ','; keepempty=true)
        case_id = fields[1]
        T = parse(Float64, fields[2])
        P = parse(Float64, fields[3])
        x1 = parse(Float64, fields[4])
        names = isempty(fields[6]) ? [fields[5]] : [fields[5], fields[6]]
        interaction = parse(Float64, fields[7])
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        p = parameters(names, interaction)
        expected = parse.(Float64, fields[8:12])
        result = state(T, P, x, p)
        @testset "$case_id" begin
            @test result.converged
            if result.converged
                # The public calculator displays rounded results and may
                # use slightly different historical physical constants.
                @test isapprox(result.rho_mol_m3, expected[1];
                               atol=0.12, rtol=3.0e-5)
                @test isapprox(result.Z, expected[2];
                               atol=8.0e-5, rtol=3.0e-5)
                @test isapprox(result.Ares_J_mol, expected[3];
                               atol=0.25, rtol=1.0e-4)
                @test isapprox(result.Hres_J_mol, expected[4];
                               atol=1.0, rtol=2.0e-4)
                @test isapprox(result.Sres_J_mol_K, expected[5];
                               atol=0.006, rtol=3.0e-4)
                @test isapprox(result.P_Pa, P; rtol=1.0e-7)
                @test all(isfinite, result.lnphi)
            end
        end
    end
end

@testset "Thermodynamic identities and derivatives" begin
    p = parameters(["N2", "CH4"], 0.03)
    x = [0.37, 0.63]
    T = 245.0
    P = 4.3e6
    s = state(T, P, x, p)
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        h = 1.0e-5
        rp = pressure(T, rho * (1.0 + h), x, p)
        rm = pressure(T, rho * (1.0 - h), x, p)
        @test rp.converged && rm.converged
        if rp.converged && rm.converged
            da_drho = (rp.Ares_J_mol - rm.Ares_J_mol) /
                      (2.0 * h * rho * R * T)
            @test isapprox(1.0 + rho * da_drho, s.Z;
                           atol=2.0e-7, rtol=2.0e-6)
        end

        tp = T * (1.0 + h)
        tm = T * (1.0 - h)
        ap = pressure(tp, rho, x, p)
        am = pressure(tm, rho, x, p)
        @test ap.converged && am.converged
        if ap.converged && am.converged
            da_dT = (ap.Ares_J_mol / (R * tp) -
                     am.Ares_J_mol / (R * tm)) / (tp - tm)
            expected_H = R * T * (-T * da_dT + s.Z - 1.0)
            @test isapprox(s.Hres_J_mol, expected_H;
                           atol=0.002, rtol=2.0e-6)
        end

        @test isapprox(
            s.Hres_J_mol - T * s.Sres_J_mol_K,
            s.Ares_J_mol + R * T * (s.Z - 1.0);
            atol=1.0e-9, rtol=1.0e-10)
        @test isapprox(
            s.Sres_PT_J_mol_K - s.Sres_J_mol_K,
            R * log(s.Z); atol=1.0e-11)
        @test isapprox(
            sum(x .* s.lnphi),
            s.Ares_J_mol / (R * T) + s.Z - 1.0 - log(s.Z);
            atol=1.0e-10)

        # Differentiate total residual Helmholtz energy with respect to
        # component mole numbers at fixed volume, using one total mole
        # at the unperturbed state. This independently checks mu_res.
        for i in eachindex(x)
            amounts_plus = copy(x)
            amounts_minus = copy(x)
            amounts_plus[i] += h
            amounts_minus[i] -= h
            np = sum(amounts_plus)
            nm = sum(amounts_minus)
            xp = amounts_plus / np
            xm = amounts_minus / nm
            ep = pressure(T, rho * np, xp, p)
            em = pressure(T, rho * nm, xm, p)
            @test ep.converged && em.converged
            if ep.converged && em.converged
                mu_fd = (np * ep.Ares_J_mol - nm * em.Ares_J_mol) /
                        (2.0 * h * R * T)
                @test isapprox(mu_fd, s.lnphi[i] + log(s.Z);
                               atol=3.0e-6, rtol=3.0e-6)
            end
        end
    end
end

@testset "Ordering and dilute limit" begin
    p = parameters(["N2", "CH4"], 0.03)
    x = [0.31, 0.69]
    a = state(298.15, 6.7e6, x, p)
    b = evaluate_state(
        298.15, 6.7e6, reverse(x), reverse(p.m), reverse(p.sigma),
        reverse(p.epsilon), reverse(p.M), p.kij[[2, 1], [2, 1]], "stable")
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-10)
        @test isapprox(a.Hres_J_mol, b.Hres_J_mol; rtol=1.0e-10)
        @test isapprox(a.lnphi, reverse(b.lnphi); atol=1.0e-10)
    end

    dilute = state(298.15, 0.1, x, p, "vapor")
    @test dilute.converged
    if dilute.converged
        @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
        @test isapprox(dilute.rho_mol_m3, 0.1 / (R * 298.15);
                       rtol=1.0e-8)
        @test maximum(abs.(dilute.lnphi)) < 1.0e-8
        @test abs(dilute.Hres_J_mol) < 1.0e-4
    end
end

@testset "Cryogenic branches and pressure round trips" begin
    p = parameters(["N2", "CH4"], 0.03)
    x = [0.2, 0.8]
    L = state(90.0, 1.5e5, x, p, "liquid")
    V = state(90.0, 1.5e5, x, p, "vapor")
    @test L.converged && V.converged
    if L.converged && V.converged
        @test L.rho_mol_m3 > V.rho_mol_m3
        for s in (L, V)
            result = pressure(90.0, s.rho_mol_m3, x, p)
            @test result.converged
            @test isapprox(result.P_Pa, 1.5e5; atol=0.02, rtol=1.0e-7)
            @test isapprox(result.Z, s.Z; atol=1.0e-10)
        end
        S = state(90.0, 1.5e5, x, p, "stable")
        @test S.converged
        if S.converged
            gS = sum(x .* S.lnphi)
            @test gS <= min(sum(x .* L.lnphi), sum(x .* V.lnphi)) + 1.0e-9
        end
    end
end

@testset "Binary coexistence and pure endpoints" begin
    p = parameters(["N2", "CH4"], 0.03)
    x = [0.2, 0.8]
    bubble = bubble_point(
        110.0, x, p.m, p.sigma, p.epsilon, p.M, p.kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test all(y -> 0.0 < y < 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        PL = pressure(110.0, bubble.rho_liquid_mol_m3, x, p)
        PV = pressure(110.0, bubble.rho_vapor_mol_m3, bubble.y_vapor, p)
        @test PL.converged && PV.converged
        @test isapprox(PL.P_Pa, bubble.P_Pa; atol=0.05, rtol=3.0e-7)
        @test isapprox(PV.P_Pa, bubble.P_Pa; atol=0.05, rtol=3.0e-7)
        @test maximum(abs.(
            log.(x) + bubble.lnphi_liquid -
            log.(bubble.y_vapor) - bubble.lnphi_vapor
        )) < 3.0e-7
    end

    endpoint = bubble_point(
        110.0, [0.0, 1.0], p.m, p.sigma, p.epsilon, p.M, p.kij)
    pure = parameters(["CH4"])
    saturation = bubble_point(
        110.0, [1.0], pure.m, pure.sigma, pure.epsilon, pure.M, pure.kij)
    @test endpoint.converged && saturation.converged
    if endpoint.converged && saturation.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test isapprox(endpoint.P_Pa, saturation.P_Pa; rtol=1.0e-10)
        @test saturation.rho_liquid_mol_m3 > saturation.rho_vapor_mol_m3
    end

    supercritical = bubble_point(
        300.0, [1.0], pure.m, pure.sigma, pure.epsilon, pure.M, pure.kij)
    @test !supercritical.converged
end

@testset "Arbitrary explicit parameters and rejected inputs" begin
    m = [1.137, 2.473]
    sigma = [3.19, 3.81]
    epsilon = [101.7, 224.8]
    masses = [25.2, 61.4]
    k = [0.0 0.017; 0.017 0.0]
    x = [0.43, 0.57]
    s = evaluate_state(390.0, 2.7e6, x, m, sigma, epsilon, masses, k, "stable")
    @test s.converged
    if s.converged
        p = evaluate_pressure(390.0, s.rho_mol_m3, x, m, sigma, epsilon, k)
        @test p.converged
        @test isapprox(p.P_Pa, 2.7e6; rtol=1.0e-7)
    end

    p = parameters(["N2", "CH4"], 0.03)
    @test_throws ArgumentError state(0.0, 1.0e5, [0.5, 0.5], p)
    @test_throws ArgumentError state(100.0, -1.0, [0.5, 0.5], p)
    @test_throws ArgumentError state(100.0, 1.0e5, [0.2, 0.2], p)
    @test_throws ArgumentError state(100.0, 1.0e5, [-0.1, 1.1], p)
    @test_throws ArgumentError state(100.0, 1.0e5, [0.5, 0.5], p, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        100.0, 0.0, [0.5, 0.5], p.m, p.sigma, p.epsilon, p.kij)
    @test_throws ArgumentError evaluate_pressure(
        100.0, 100.0, [0.5, 0.5], [1.0], p.sigma, p.epsilon, p.kij)
    @test_throws ArgumentError evaluate_pressure(
        100.0, 100.0, [0.5, 0.5], p.m, p.sigma, p.epsilon,
        [0.0 0.03; 0.04 0.0])
    @test_throws ArgumentError evaluate_pressure(
        100.0, 100.0, [0.5, 0.5], p.m, p.sigma, p.epsilon,
        [0.1 0.03; 0.03 0.0])

    excessive = evaluate_pressure(
        100.0, 1.0e9, [0.5, 0.5], p.m, p.sigma, p.epsilon, p.kij)
    @test !excessive.converged
end