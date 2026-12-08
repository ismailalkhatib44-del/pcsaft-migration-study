using Test
using FrozenPCSAFT

# Supplied parameters are validation fixtures only. The library has no database.
const FIXTURES = Dict(
    "N2" => (1.2414, 3.2992, 89.223, 28.0134),
    "CH4" => (1.0000, 3.7039, 150.030, 16.0425),
    "propane" => (2.0020, 3.6184, 208.110, 44.0956),
    "n-hexane" => (3.0576, 3.7983, 236.770, 86.1754),
)

function fixture_parameters(names)
    return (
        [FIXTURES[name][1] for name in names],
        [FIXTURES[name][2] for name in names],
        [FIXTURES[name][3] for name in names],
        [FIXTURES[name][4] for name in names],
    )
end

@testset "Public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        row = split(line, ','; keepempty=true)
        identifier = String(row[1])
        names = isempty(row[3]) ?
                [String(row[2])] : [String(row[2]), String(row[3])]
        m, sigma, energy, mass = fixture_parameters(names)
        T, P, x1, interaction = parse.(Float64, row[4:7])
        expected_rho, expected_Z, expected_A, expected_H, expected_S =
            parse.(Float64, row[8:12])
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(length(names), length(names))
        if length(names) == 2
            kij[1, 2] = interaction
            kij[2, 1] = interaction
        end
        @testset "$identifier" begin
            s = evaluate_state(T, P, x, m, sigma, energy, mass, kij, "stable")
            @test s.converged
            if s.converged
                # Reference values are displayed with limited precision.
                @test isapprox(s.rho_mol_m3, expected_rho; rtol=5e-4, atol=0.02)
                @test isapprox(s.Z, expected_Z; rtol=2e-4, atol=1e-4)
                @test isapprox(s.Ares_J_mol, expected_A; rtol=8e-4, atol=0.03)
                @test isapprox(s.Hres_J_mol, expected_H; rtol=8e-4, atol=0.15)
                @test isapprox(s.Sres_J_mol_K, expected_S; rtol=2e-3, atol=0.003)
                pressure = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, energy, kij)
                @test pressure.converged
                @test isapprox(pressure.P_Pa, P; rtol=2e-9, atol=1e-5)
                @test isapprox(pressure.Z, s.Z; rtol=2e-12)
                @test isapprox(
                    s.rho_mass_kg_m3,
                    s.rho_mol_m3 * sum(x .* mass) / 1000.0;
                    rtol=2e-14,
                )
            end
        end
    end
end

@testset "Zero-density and hard-sphere limits" begin
    T = 300.0
    m, sigma, energy = [1.0], [3.0], [0.0]
    x, kij = [1.0], zeros(1, 1)
    zero_density = evaluate_pressure(T, 0.0, x, m, sigma, energy, kij)
    @test zero_density.converged
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0

    eta = 0.1
    d = 0.88 * sigma[1]
    rho = eta / ((pi / 6.0) * AVOGADRO * 1e-30 * d^3)
    result = evaluate_pressure(T, rho, x, m, sigma, energy, kij)
    Zcs = (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3
    acs = (4.0 * eta - 3.0 * eta^2) / (1.0 - eta)^2
    @test result.converged
    @test isapprox(result.Z, Zcs; rtol=2e-13)
    @test isapprox(result.Ares_J_mol / (R * T), acs; rtol=2e-13)

    methane = fixture_parameters(["CH4"])
    dilute = evaluate_pressure(
        T, 1e-7, [1.0], methane[1], methane[2], methane[3], zeros(1, 1))
    @test dilute.converged
    @test abs(dilute.Z - 1.0) < 1e-9
    @test abs(dilute.Ares_J_mol) < 1e-6
end

@testset "Thermodynamic consistency and ordering" begin
    m, sigma, energy, mass = fixture_parameters(["CH4", "propane"])
    x = [0.35, 0.65]
    kij = [0.0 0.015; 0.015 0.0]
    T, rho = 400.0, 2000.0
    fixed = evaluate_pressure(T, rho, x, m, sigma, energy, kij)
    @test fixed.converged
    @test fixed.P_Pa > 0.0
    state = evaluate_state(T, fixed.P_Pa, x, m, sigma, energy, mass, kij, "stable")
    @test state.converged

    reduced_a(t, r) =
        evaluate_pressure(t, r, x, m, sigma, energy, kij).Ares_J_mol / (R * t)
    dr = rho * 1e-4
    dt = 0.02
    arho_fd = (reduced_a(T, rho + dr) - reduced_a(T, rho - dr)) / (2.0 * dr)
    aT_fd = (reduced_a(T + dt, rho) - reduced_a(T - dt, rho)) / (2.0 * dt)
    @test isapprox(fixed.Z, 1.0 + rho * arho_fd; rtol=3e-7, atol=3e-7)
    if state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=2e-8)
        expected_H = R * T * (-T * aT_fd + fixed.Z - 1.0)
        @test isapprox(state.Hres_J_mol, expected_H; rtol=3e-7, atol=3e-4)
        a = state.Ares_J_mol / (R * T)
        @test isapprox(
            sum(x .* state.lnphi),
            a + state.Z - 1.0 - log(state.Z);
            rtol=2e-12, atol=2e-12,
        )
        @test isapprox(
            state.Hres_J_mol - T * state.Sres_J_mol_K,
            state.Ares_J_mol + R * T * (state.Z - 1.0);
            rtol=2e-12, atol=2e-9,
        )
        @test isapprox(
            state.Sres_TP_J_mol_K,
            state.Sres_J_mol_K + R * log(state.Z);
            rtol=2e-12, atol=2e-12,
        )

        permutation = [2, 1]
        permuted = evaluate_state(
            T, fixed.P_Pa, x[permutation], m[permutation], sigma[permutation],
            energy[permutation], mass[permutation], kij[permutation, permutation],
            "stable",
        )
        @test permuted.converged
        if permuted.converged
            @test isapprox(state.rho_mol_m3, permuted.rho_mol_m3; rtol=2e-9)
            @test isapprox(state.Hres_J_mol, permuted.Hres_J_mol; rtol=2e-9)
            @test isapprox(state.lnphi, permuted.lnphi[permutation]; rtol=2e-9, atol=2e-10)
        end
    end

    endpoint = evaluate_state(
        298.15, 1e6, [1.0, 0.0], m, sigma, energy, mass, kij, "stable")
    pure = evaluate_state(
        298.15, 1e6, [1.0], m[1:1], sigma[1:1], energy[1:1], mass[1:1],
        zeros(1, 1), "stable")
    @test endpoint.converged && pure.converged
    if endpoint.converged && pure.converged
        @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=2e-10)
        @test isapprox(endpoint.lnphi[1], pure.lnphi[1]; rtol=2e-10, atol=2e-12)
        @test all(isfinite, endpoint.lnphi)
    end
end

function check_bubble(T, x, names)
    m, sigma, energy, mass = fixture_parameters(names)
    kij = zeros(length(names), length(names))
    b = bubble_point(T, x, m, sigma, energy, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=2e-14)
        @test all(y -> y >= 0.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > 1.01 * b.rho_vapor_mol_m3
        liquid = evaluate_state(T, b.P_Pa, x, m, sigma, energy, mass, kij, "liquid")
        vapor = evaluate_state(
            T, b.P_Pa, b.y_vapor, m, sigma, energy, mass, kij, "vapor")
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            @test isapprox(liquid.rho_mol_m3, b.rho_liquid_mol_m3; rtol=2e-8)
            @test isapprox(vapor.rho_mol_m3, b.rho_vapor_mol_m3; rtol=2e-8)
            for i in eachindex(x)
                if x[i] > 0.0
                    error = log(x[i]) + liquid.lnphi[i] -
                            log(b.y_vapor[i]) - vapor.lnphi[i]
                    @test abs(error) < 3e-7
                else
                    @test b.y_vapor[i] == 0.0
                end
            end
        end
        @test b.pressure_relative_residual <= 2e-8
        @test b.fugacity_log_residual <= 2e-7
    end
end

@testset "Bubble equilibrium" begin
    check_bubble(300.0, [0.4, 0.6], ["propane", "n-hexane"])
    check_bubble(150.0, [1.0, 0.0], ["CH4", "propane"])
end

@testset "Input validation" begin
    m, sigma, energy, mass = fixture_parameters(["CH4"])
    kij = zeros(1, 1)
    @test_throws ArgumentError evaluate_state(
        0.0, 1e5, [1.0], m, sigma, energy, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [1.0], m, sigma, energy, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], m, sigma, energy, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.8], m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [1.0], m, [3.0, 4.0], energy, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [1.0], m, sigma, energy, ones(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [1.0], m, sigma, [-1.0], kij)
    @test_throws DomainError evaluate_pressure(
        300.0, 1e8, [1.0], m, sigma, energy, kij)

    mb, sb, eb, massb = fixture_parameters(["CH4", "propane"])
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.5, 0.5], mb, sb, eb, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError bubble_point(
        300.0, [-0.1, 1.1], mb, sb, eb, massb, zeros(2, 2))
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [0.5, 0.5], mb, sb, eb, [16.0], zeros(2, 2), "stable")
end