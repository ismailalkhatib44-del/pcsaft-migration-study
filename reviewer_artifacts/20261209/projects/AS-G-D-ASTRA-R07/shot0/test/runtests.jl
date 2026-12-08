using Test
using PCSAFT

# These identifiers and numerical reference values occur only in tests.
# Entries: molar mass [g/mol], m, sigma [angstrom], epsilon/k [K].
const COMPONENTS = Dict(
    "N2" => (28.0134, 1.2414, 3.2992, 89.223),
    "CH4" => (16.0425, 1.0000, 3.7039, 150.030),
    "propane" => (44.0956, 2.0020, 3.6184, 208.110),
    "n-hexane" => (86.1754, 3.0576, 3.7983, 236.770)
)

function parameters(names)
    p = [COMPONENTS[name] for name in names]
    return (
        mass=[v[1] for v in p], m=[v[2] for v in p],
        sigma=[v[3] for v in p], epsilon=[v[4] for v in p]
    )
end

@testset "Public reference states" begin
    filename = joinpath(@__DIR__, "fixtures", "public_reference.csv")
    for line in readlines(filename)[2:end]
        fields = split(line, ','; keepempty=true)
        id = fields[1]
        T, P, x1 = parse.(Float64, fields[2:4])
        names = isempty(fields[6]) ?
                [String(fields[5])] :
                [String(fields[5]), String(fields[6])]
        p = parameters(names)
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(length(names), length(names))
        if length(names) == 2
            kij[1, 2] = kij[2, 1] = parse(Float64, fields[7])
        end
        expected = parse.(Float64, fields[8:12])
        @testset "$id" begin
            s = evaluate_state(
                T, P, x, p.m, p.sigma, p.epsilon, p.mass, kij, "stable"
            )
            @test s.converged
            if s.converged
                # Reference values are displayed, rounded web results.
                # The implementation uses the contract's modern R and NA.
                @test isapprox(s.rho_mol_m3, expected[1]; rtol=5e-4, atol=0.03)
                @test isapprox(s.Z, expected[2]; rtol=1e-4, atol=8e-5)
                @test isapprox(s.Ares_J_mol, expected[3]; rtol=5e-4, atol=0.015)
                @test isapprox(s.Hres_J_mol, expected[4]; rtol=2e-3, atol=0.12)
                @test isapprox(s.Sres_J_mol_K, expected[5]; rtol=3e-3, atol=0.002)

                fixed = evaluate_pressure(
                    T, s.rho_mol_m3, x, p.m, p.sigma, p.epsilon, kij
                )
                @test fixed.converged
                @test isapprox(fixed.P_Pa, P; rtol=1e-8, atol=2e-5)
                @test isapprox(fixed.Ares_J_mol, s.Ares_J_mol; rtol=1e-11, atol=1e-9)
                @test isapprox(
                    s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                    s.Gres_J_mol; rtol=1e-11, atol=1e-8
                )
                @test isapprox(
                    sum(x .* s.lnphi),
                    s.Gres_J_mol / (PCSAFT.R * T);
                    rtol=1e-10, atol=1e-11
                )
            end
        end
    end
end

@testset "Dilute limit and parameter validation" begin
    p = parameters(["CH4"])
    kij = zeros(1, 1)
    vacuum = evaluate_pressure(300.0, 0.0, [1.0], p.m, p.sigma, p.epsilon, kij)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0

    dilute = evaluate_state(
        300.0, 1.0, [1.0], p.m, p.sigma, p.epsilon, p.mass, kij, "stable"
    )
    @test dilute.converged
    @test abs(dilute.Z - 1.0) < 1e-6
    @test abs(dilute.lnphi[1]) < 1e-6
    @test isapprox(dilute.rho_mol_m3, 1.0 / (PCSAFT.R * 300.0); rtol=1e-6)

    @test_throws ArgumentError evaluate_pressure(
        0.0, 1.0, [1.0], p.m, p.sigma, p.epsilon, kij
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], p.m, p.sigma, p.epsilon, kij
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.9], p.m, p.sigma, p.epsilon, kij
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], p.m, p.sigma, p.epsilon, p.mass, kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], p.m, p.sigma, p.epsilon, p.mass, kij, "unknown"
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [1.0], [-1.0], p.sigma, p.epsilon, kij
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [1.0], p.m, p.sigma, p.epsilon, ones(1, 1)
    )
end

@testset "Independent derivative checks" begin
    p = parameters(["CH4", "propane"])
    x = [0.35, 0.65]
    kij = [0.0 0.017; 0.017 0.0]
    T, rho = 320.0, 1800.0
    drho = 0.01
    base = evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, kij)
    plus = evaluate_pressure(T, rho + drho, x, p.m, p.sigma, p.epsilon, kij)
    minus = evaluate_pressure(T, rho - drho, x, p.m, p.sigma, p.epsilon, kij)
    dadrho = (plus.Ares_J_mol - minus.Ares_J_mol) /
              (2.0 * drho * PCSAFT.R * T)
    @test isapprox(base.Z, 1.0 + rho * dadrho; rtol=2e-7, atol=2e-8)

    s = evaluate_state(
        320.0, 2.0e6, x, p.m, p.sigma, p.epsilon, p.mass, kij, "stable"
    )
    @test s.converged
    if s.converged
        dt = 0.002
        ap = evaluate_pressure(
            320.0 + dt, s.rho_mol_m3, x, p.m, p.sigma, p.epsilon, kij
        ).Ares_J_mol / (PCSAFT.R * (320.0 + dt))
        am = evaluate_pressure(
            320.0 - dt, s.rho_mol_m3, x, p.m, p.sigma, p.epsilon, kij
        ).Ares_J_mol / (PCSAFT.R * (320.0 - dt))
        derivative = (ap - am) / (2.0 * dt)
        expectedH = PCSAFT.R * 320.0 * (-320.0 * derivative + s.Z - 1.0)
        @test isapprox(s.Hres_J_mol, expectedH; rtol=2e-7, atol=2e-5)
    end
end

@testset "Permutation and pure-component limits" begin
    p = parameters(["N2", "CH4"])
    x = [0.3, 0.7]
    kij = [0.0 0.03; 0.03 0.0]
    a = evaluate_state(
        298.15, 8e6, x, p.m, p.sigma, p.epsilon, p.mass, kij, "stable"
    )
    order = [2, 1]
    b = evaluate_state(
        298.15, 8e6, x[order], p.m[order], p.sigma[order],
        p.epsilon[order], p.mass[order], kij[order, order], "stable"
    )
    @test a.converged && b.converged
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-9)
    @test isapprox(a.Hres_J_mol, b.Hres_J_mol; rtol=1e-9)
    @test isapprox(a.lnphi, b.lnphi[order]; rtol=1e-9, atol=1e-10)

    pure = evaluate_state(
        310.0, 1e6, [1.0], p.m[1:1], p.sigma[1:1],
        p.epsilon[1:1], p.mass[1:1], zeros(1, 1), "stable"
    )
    limit = evaluate_state(
        310.0, 1e6, [1.0, 0.0], p.m, p.sigma,
        p.epsilon, p.mass, kij, "stable"
    )
    @test pure.converged && limit.converged
    @test isapprox(pure.rho_mol_m3, limit.rho_mol_m3; rtol=1e-9)
    @test isapprox(pure.Ares_J_mol, limit.Ares_J_mol; rtol=1e-9, atol=1e-9)
    @test isapprox(pure.lnphi[1], limit.lnphi[1]; rtol=1e-9, atol=1e-10)
    @test all(isfinite, limit.lnphi)

    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, x, p.m, p.sigma, p.epsilon, [0.0 0.03; 0.02 0.0]
    )
end

@testset "Binary bubble and pure endpoint closure" begin
    p = parameters(["CH4", "propane"])
    kij = zeros(2, 2)
    x = [0.3, 0.7]
    bubble = bubble_point(220.0, x, p.m, p.sigma, p.epsilon, p.mass, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test bubble.eta_liquid > bubble.eta_vapor
        liquid = evaluate_state(
            220.0, bubble.P_Pa, x, p.m, p.sigma, p.epsilon,
            p.mass, kij, "liquid"
        )
        vapor = evaluate_state(
            220.0, bubble.P_Pa, bubble.y_vapor, p.m, p.sigma,
            p.epsilon, p.mass, kij, "vapor"
        )
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            residual = log.(x) + liquid.lnphi -
                       log.(bubble.y_vapor) - vapor.lnphi
            @test maximum(abs.(residual)) < 2e-7
            @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1e-8)
            @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1e-8)
        end
    end

    endpoint = bubble_point(
        250.0, [0.0, 1.0], p.m, p.sigma, p.epsilon, p.mass, kij
    )
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.eta_liquid > endpoint.eta_vapor
        @test endpoint.fugacity_log_residual < 2e-7
    end
end