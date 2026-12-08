using Test
using TitanPCSAFT

const RGAS = 8.31446261815324

# These names and parameter rows are validation fixtures only.
const FIXTURES = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    "CH4" => (m=1.0, sigma=3.7039, epsilon=150.030, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
)

@testset "Supplied public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        row = split(line, ','; keepempty=true)
        case_id = String(row[1])
        T = parse(Float64, row[2])
        P = parse(Float64, row[3])
        fraction = parse(Float64, row[4])
        names = isempty(row[6]) ?
            [String(row[5])] : [String(row[5]), String(row[6])]
        parameters = [FIXTURES[name] for name in names]
        m = [p.m for p in parameters]
        sigma = [p.sigma for p in parameters]
        epsilon = [p.epsilon for p in parameters]
        masses = [p.mass for p in parameters]
        n = length(names)
        x = n == 1 ? [1.0] : [fraction, 1.0 - fraction]
        kij = zeros(Float64, n, n)
        if n == 2
            kij[1, 2] = parse(Float64, row[7])
            kij[2, 1] = kij[1, 2]
        end
        expected = parse.(Float64, row[8:12])

        @testset "$case_id" begin
            result = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
            @test result.converged
            if result.converged
                # The supplied calculator displays rounded output.
                @test isapprox(result.rho_mol_m3, expected[1]; rtol=3e-4, atol=0.02)
                @test isapprox(result.Z, expected[2]; rtol=2e-4, atol=6e-5)
                @test isapprox(result.Ares_J_mol, expected[3]; rtol=1e-3, atol=0.08)
                @test isapprox(result.Hres_J_mol, expected[4]; rtol=1e-3, atol=0.10)
                @test isapprox(result.Sres_J_mol_K, expected[5]; rtol=2e-3, atol=0.01)
                @test isapprox(
                    P, result.rho_mol_m3 * RGAS * T * result.Z; rtol=2e-8,
                )
            end
        end
    end
end

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
masses = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

@testset "Zero density and dilute gas" begin
    q = evaluate_pressure(300.0, 0.0, [0.4, 0.6], m, sigma, epsilon, kij)
    @test q.converged
    @test q.P_Pa == 0.0
    @test q.Z == 1.0
    @test q.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1e-8, [0.4, 0.6], m, sigma, epsilon, kij)
    @test dilute.converged
    @test abs(dilute.Z - 1.0) < 1e-8
    @test abs(dilute.Ares_J_mol) < 1e-5
    @test isapprox(dilute.P_Pa, 1e-8 * RGAS * 300.0; rtol=1e-8)
end

@testset "Thermodynamic derivative identities" begin
    T = 220.0
    rho = 2500.0
    x = [0.4, 0.6]
    q = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    @test q.converged
    @test q.P_Pa > 0.0
    state = evaluate_state(T, q.P_Pa, x, m, sigma, epsilon, masses, kij, "stable")
    @test state.converged

    if state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=2e-8)
        drho = rho * 2e-5
        plus = evaluate_pressure(T, rho + drho, x, m, sigma, epsilon, kij)
        minus = evaluate_pressure(T, rho - drho, x, m, sigma, epsilon, kij)
        dA_drho = (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * drho)
        predicted_pressure = rho * RGAS * T + rho^2 * dA_drho
        @test isapprox(q.P_Pa, predicted_pressure; rtol=3e-6)

        dT = T * 2e-5
        warm = evaluate_pressure(T + dT, rho, x, m, sigma, epsilon, kij)
        cold = evaluate_pressure(T - dT, rho, x, m, sigma, epsilon, kij)
        dA_dT = (warm.Ares_J_mol - cold.Ares_J_mol) / (2.0 * dT)
        h_from_A = q.Ares_J_mol - T * dA_dT + q.P_Pa / rho - RGAS * T
        @test isapprox(state.Hres_J_mol, h_from_A; rtol=3e-6, atol=1e-4)
        @test isapprox(state.Sres_J_mol_K, -dA_dT; rtol=3e-6, atol=1e-6)

        @test isapprox(
            state.Hres_J_mol - state.Ares_J_mol - T * state.Sres_J_mol_K,
            RGAS * T * (state.Z - 1.0); rtol=1e-10, atol=1e-8,
        )
        @test isapprox(
            state.Sres_PT_J_mol_K,
            state.Sres_J_mol_K + RGAS * log(state.Z); atol=1e-12,
        )
        @test isapprox(
            sum(x .* state.lnphi),
            state.Ares_J_mol / (RGAS * T) + state.Z - 1.0 - log(state.Z);
            rtol=1e-10, atol=1e-12,
        )
    end
end

@testset "Component permutation and molar mass conversion" begin
    x = [0.3, 0.7]
    q = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, masses, kij, "stable")
    order = [2, 1]
    permuted = evaluate_state(
        298.15, 8e6, x[order], m[order], sigma[order], epsilon[order],
        masses[order], kij[order, order], "stable",
    )
    @test q.converged && permuted.converged
    if q.converged && permuted.converged
        @test isapprox(q.rho_mol_m3, permuted.rho_mol_m3; rtol=1e-9)
        @test isapprox(q.Ares_J_mol, permuted.Ares_J_mol; rtol=1e-9)
        @test isapprox(q.lnphi[order], permuted.lnphi; rtol=1e-9, atol=1e-10)
        @test isapprox(q.rho_kg_m3, q.rho_mol_m3 * sum(x .* masses) / 1000.0)
    end

    heavier = evaluate_state(
        298.15, 8e6, x, m, sigma, epsilon, 2.0 .* masses, kij, "stable",
    )
    @test heavier.converged
    if q.converged && heavier.converged
        @test isapprox(q.rho_mol_m3, heavier.rho_mol_m3; rtol=1e-12)
        @test isapprox(2.0 * q.rho_kg_m3, heavier.rho_kg_m3; rtol=1e-12)
    end
end

@testset "Pure component and absent component" begin
    pure = evaluate_state(
        298.15, 1e6, [1.0], [m[1]], [sigma[1]], [epsilon[1]],
        [masses[1]], zeros(1, 1), "stable",
    )
    absent = evaluate_state(
        298.15, 1e6, [1.0, 0.0], m, sigma, epsilon, masses, kij, "stable",
    )
    @test pure.converged && absent.converged
    if pure.converged && absent.converged
        @test isapprox(pure.rho_mol_m3, absent.rho_mol_m3; rtol=1e-9)
        @test isapprox(pure.lnphi[1], absent.lnphi[1]; rtol=1e-9, atol=1e-10)
        @test all(isfinite, absent.lnphi)
        @test isapprox(
            pure.lnphi[1],
            pure.Ares_J_mol / (RGAS * 298.15) + pure.Z - 1.0 - log(pure.Z);
            atol=1e-12,
        )
    end
end

@testset "Titan liquid and vapor branches" begin
    x = [0.2, 0.8]
    vapor = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, masses, kij, "vapor")
    liquid = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, masses, kij, "liquid")
    stable = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, masses, kij, "stable")
    @test vapor.converged && liquid.converged && stable.converged
    if vapor.converged && liquid.converged && stable.converged
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
        for result in (vapor, liquid, stable)
            check = evaluate_pressure(
                90.0, result.rho_mol_m3, x, m, sigma, epsilon, kij,
            )
            @test check.converged
            @test isapprox(check.P_Pa, 150000.0; rtol=2e-8)
        end
        gv = sum(x .* vapor.lnphi)
        gl = sum(x .* liquid.lnphi)
        gs = sum(x .* stable.lnphi)
        @test gs <= min(gv, gl) + 1e-8
    end
end

@testset "Binary bubble and endpoint saturation" begin
    T = 110.0
    x = [0.2, 0.8]
    bubble = bubble_point(T, x, m, sigma, epsilon, masses, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test all(z -> 0.0 < z < 1.0, bubble.y_vapor)
        @test bubble.log_fugacity_residual <= 2e-8
        liquid = evaluate_state(
            T, bubble.P_Pa, x, m, sigma, epsilon, masses, kij, "liquid",
        )
        vapor = evaluate_state(
            T, bubble.P_Pa, bubble.y_vapor, m, sigma, epsilon, masses, kij, "vapor",
        )
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            residual = log.(x) .+ liquid.lnphi .-
                       log.(bubble.y_vapor) .- vapor.lnphi
            @test maximum(abs.(residual)) < 1e-7
            @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1e-8)
            @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1e-8)
        end
        for (composition, density) in (
            (x, bubble.rho_liquid_mol_m3),
            (bubble.y_vapor, bubble.rho_vapor_mol_m3),
        )
            check = evaluate_pressure(T, density, composition, m, sigma, epsilon, kij)
            @test check.converged
            @test isapprox(check.P_Pa, bubble.P_Pa; rtol=2e-8)
        end
    end

    endpoint = bubble_point(T, [0.0, 1.0], m, sigma, epsilon, masses, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        liquid = evaluate_state(
            T, endpoint.P_Pa, [1.0], [m[2]], [sigma[2]], [epsilon[2]],
            [masses[2]], zeros(1, 1), "liquid",
        )
        vapor = evaluate_state(
            T, endpoint.P_Pa, [1.0], [m[2]], [sigma[2]], [epsilon[2]],
            [masses[2]], zeros(1, 1), "vapor",
        )
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            @test abs(liquid.lnphi[1] - vapor.lnphi[1]) < 1e-7
        end
    end
end

@testset "Input rejection" begin
    @test_throws ArgumentError evaluate_pressure(
        0.0, 100.0, [0.5, 0.5], m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [0.5, 0.5], m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [0.5, 0.5], m, sigma, epsilon, masses, kij, "stable",
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.4], m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [-0.1, 1.1], m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], m, sigma, epsilon, [0.0 0.1; 0.0 0.0],
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [0.5, 0.5], m, sigma, epsilon, masses, kij, "unknown",
    )
    @test_throws DomainError evaluate_pressure(
        300.0, 1e9, [0.5, 0.5], m, sigma, epsilon, kij,
    )
end