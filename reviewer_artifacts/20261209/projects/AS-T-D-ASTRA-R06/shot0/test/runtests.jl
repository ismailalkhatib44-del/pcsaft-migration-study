using Test
using TitanPCSAFT

const RGAS = 8.31446261815324

# Validation fixtures only. No component identities occur in the EOS code.
const PARAMETERS = Dict(
    "N2"       => (28.0134, 1.2414, 3.2992, 89.223),
    "CH4"      => (16.0425, 1.0000, 3.7039, 150.030),
    "propane"  => (44.0956, 2.0020, 3.6184, 208.110),
    "n-hexane" => (86.1754, 3.0576, 3.7983, 236.770)
)

function parameters(names)
    values = [PARAMETERS[name] for name in names]
    mass = [p[1] for p in values]
    m = [p[2] for p in values]
    sigma = [p[3] for p in values]
    epsilon = [p[4] for p in values]
    return m, sigma, epsilon, mass
end

@testset "Frozen public reference" begin
    rows = readlines(joinpath(@__DIR__, "public_states.csv"))
    for line in rows[2:end]
        isempty(strip(line)) && continue
        row = split(line, ','; keepempty=true)
        @testset "$(row[1])" begin
            T = parse(Float64, row[2])
            P = parse(Float64, row[3])
            x1 = parse(Float64, row[4])
            names = isempty(row[6]) ? [row[5]] : [row[5], row[6]]
            m, sigma, epsilon, mass = parameters(names)
            n = length(names)
            x = n == 1 ? [1.0] : [x1, 1.0 - x1]
            k = zeros(n, n)
            if n == 2
                k[1, 2] = k[2, 1] = parse(Float64, row[7])
            end
            state = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
            @test state.converged
            if state.converged
                # Reference displays are rounded, and its physical constants
                # need not have the exact precision mandated by this contract.
                @test isapprox(state.rho_mol_m3, parse(Float64, row[8]);
                               rtol=2.0e-4, atol=0.02)
                @test isapprox(state.rho_mass_kg_m3, parse(Float64, row[9]);
                               rtol=2.0e-4, atol=0.015)
                @test isapprox(state.Z, parse(Float64, row[10]);
                               rtol=2.0e-4, atol=6.0e-5)
                @test isapprox(state.Ares_J_mol, parse(Float64, row[11]);
                               rtol=3.0e-4, atol=0.025)
                @test isapprox(state.Hres_J_mol, parse(Float64, row[12]);
                               rtol=3.0e-4, atol=0.06)
                @test isapprox(state.Sres_J_mol_K, parse(Float64, row[13]);
                               rtol=4.0e-4, atol=0.002)
                direct = evaluate_pressure(T, state.rho_mol_m3, x,
                                           m, sigma, epsilon, k)
                @test direct.converged
                @test isapprox(direct.P_Pa, P; rtol=1.0e-8)
                @test isapprox(direct.Ares_J_mol, state.Ares_J_mol;
                               rtol=1.0e-10, atol=1.0e-9)
            end
        end
    end
end

@testset "Thermodynamic identities and ordering" begin
    m, sigma, epsilon, mass = parameters(["N2", "CH4"])
    k = [0.0 0.03; 0.03 0.0]
    T = 298.15
    P = 2.0e6
    x = [0.35, 0.65]
    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    @test state.converged
    if state.converged
        rho = state.rho_mol_m3
        drho = 1.0e-4 * rho
        lower = evaluate_pressure(T, rho - drho, x, m, sigma, epsilon, k)
        upper = evaluate_pressure(T, rho + drho, x, m, sigma, epsilon, k)
        da_drho = (upper.Ares_J_mol - lower.Ares_J_mol) / (2.0 * drho)
        @test isapprox(state.Z - 1.0, rho * da_drho / (RGAS * T);
                       rtol=3.0e-6, atol=1.0e-9)

        dt = 1.0e-4 * T
        lowerT = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, k)
        upperT = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, k)
        da_dT = (upperT.Ares_J_mol - lowerT.Ares_J_mol) / (2.0 * dt)
        expectedH = state.Ares_J_mol - T * da_dT +
                    RGAS * T * (state.Z - 1.0)
        @test isapprox(state.Hres_J_mol, expectedH; rtol=3.0e-6, atol=1.0e-5)
        @test isapprox(state.Sres_J_mol_K, -da_dT; rtol=3.0e-6, atol=1.0e-7)
        @test isapprox(state.Sres_PT_J_mol_K,
                       state.Sres_J_mol_K + RGAS * log(state.Z);
                       rtol=1.0e-12, atol=1.0e-12)
        @test isapprox(state.Gres_J_mol,
                       state.Hres_J_mol - T * state.Sres_PT_J_mol_K;
                       rtol=1.0e-11, atol=1.0e-9)
        @test isapprox(sum(x .* state.lnphi),
                       state.Gres_J_mol / (RGAS * T);
                       rtol=1.0e-10, atol=1.0e-11)

        # Independent extensive-Helmholtz finite difference at fixed T,V.
        volume = 1.0 / rho
        function extensive_ares(amounts)
            ntotal = sum(amounts)
            result = evaluate_pressure(T, ntotal / volume, amounts ./ ntotal,
                                       m, sigma, epsilon, k)
            return ntotal * result.Ares_J_mol
        end
        for i in 1:2
            plus = copy(x)
            minus = copy(x)
            h = 1.0e-5
            plus[i] += h
            minus[i] -= h
            mu = (extensive_ares(plus) - extensive_ares(minus)) /
                 (2.0 * h * RGAS * T)
            @test isapprox(mu, state.lnphi[i] + log(state.Z);
                           rtol=3.0e-6, atol=1.0e-8)
        end

        order = [2, 1]
        reversed = evaluate_state(T, P, x[order], m[order], sigma[order],
                                  epsilon[order], mass[order], k[order, order],
                                  "stable")
        @test reversed.converged
        if reversed.converged
            @test isapprox(reversed.rho_mol_m3, rho; rtol=1.0e-9)
            @test isapprox(reversed.lnphi, state.lnphi[order];
                           rtol=1.0e-8, atol=1.0e-10)
        end
    end

    endpoint = evaluate_state(T, P, [1.0, 0.0], m, sigma, epsilon, mass, k, "stable")
    pure = evaluate_state(T, P, [1.0], m[1:1], sigma[1:1], epsilon[1:1],
                          mass[1:1], zeros(1, 1), "stable")
    @test endpoint.converged && pure.converged
    if endpoint.converged && pure.converged
        @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-9)
        @test isapprox(endpoint.lnphi[1], pure.lnphi[1]; rtol=1.0e-8, atol=1.0e-10)
    end
end

@testset "Limits and input validation" begin
    m = [1.37, 2.23]
    sigma = [3.21, 3.91]
    epsilon = [120.0, 230.0]
    mass = [25.0, 52.0]
    x = [0.4, 0.6]
    k = [0.0 0.017; 0.017 0.0]

    zero_state = evaluate_pressure(320.0, 0.0, x, m, sigma, epsilon, k)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(320.0, 1.0e-7, x, m, sigma, epsilon, k)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
    @test abs(dilute.Ares_J_mol) < 1.0e-5

    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e5, x, m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, x, m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [0.4, 0.4], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, x, m, sigma, epsilon, mass, k, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, x, m, sigma, epsilon, [0.0 0.02; 0.03 0.0])
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], m, sigma, epsilon, k)
end

@testset "Titan branches and bubble equilibrium" begin
    m, sigma, epsilon, mass = parameters(["N2", "CH4"])
    k = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, k, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, k, "vapor")
    @test liquid.converged && vapor.converged
    if liquid.converged && vapor.converged
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    end

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, k)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-12)
        @test all(v -> 0.0 <= v <= 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        L = evaluate_state(110.0, bubble.P_Pa, x,
                           m, sigma, epsilon, mass, k, "liquid")
        V = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                           m, sigma, epsilon, mass, k, "vapor")
        @test L.converged && V.converged
        if L.converged && V.converged
            errors = log.(x) + L.lnphi - log.(bubble.y_vapor) - V.lnphi
            @test maximum(abs.(errors)) < 1.0e-6
        end
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end

    # Pure methane is supercritical here; distinct saturation phases must
    # not be reported.
    absent = bubble_point(400.0, [1.0], m[2:2], sigma[2:2], epsilon[2:2],
                          mass[2:2], zeros(1, 1))
    @test !absent.converged
end