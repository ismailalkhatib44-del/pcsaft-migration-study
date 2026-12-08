using Test
using PCSAFT

const RGAS = 8.31446261815324

# Fixtures are used only by tests. Calculation code has no compound database.
const COMPONENTS = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
)

const SYSTEMS = Dict(
    "N2" => ["N2"],
    "CH4" => ["CH4"],
    "propane" => ["propane"],
    "hexane" => ["hexane"],
    "N2_CH4" => ["N2", "CH4"],
    "CH4_propane" => ["CH4", "propane"],
    "propane_hexane" => ["propane", "hexane"],
)

function parameters(names; interaction=0.0)
    entries = [COMPONENTS[name] for name in names]
    n = length(entries)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = kij[2, 1] = interaction
    end
    return (
        m=[entry.m for entry in entries],
        sigma=[entry.sigma for entry in entries],
        epsilon=[entry.epsilon for entry in entries],
        mass=[entry.mass for entry in entries],
        kij=kij,
    )
end

state(T, P, x, p, phase="stable") =
    evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.mass, p.kij, phase)

pressure(T, rho, x, p) =
    evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, p.kij)

@testset "Frozen public reference states" begin
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))
    @test length(rows) == 21
    for row in rows[2:end]
        fields = split(strip(row), ',')
        identifier, system = fields[1], String(fields[2])
        T, P, x1 = parse.(Float64, fields[3:5])
        expected = parse.(Float64, fields[6:10])
        names = SYSTEMS[system]
        p = parameters(names; interaction=system == "N2_CH4" ? 0.030 : 0.0)
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        @testset "$identifier" begin
            result = state(T, P, x, p)
            @test result.converged
            if result.converged
                # Reference values are rounded website displays. These
                # tolerances also allow for the paper's rounded constants.
                @test isapprox(result.rho_mol_m3, expected[1]; rtol=8e-4, atol=0.02)
                @test isapprox(result.Z, expected[2]; rtol=8e-4, atol=8e-5)
                @test isapprox(result.Ares_J_mol, expected[3]; rtol=3e-3, atol=0.03)
                @test isapprox(result.Hres_J_mol, expected[4]; rtol=3e-3, atol=0.2)
                @test isapprox(result.Sres_J_mol_K, expected[5]; rtol=4e-3, atol=0.004)
                @test all(isfinite, result.lnphi)
                back = pressure(T, result.rho_mol_m3, x, p)
                @test back.converged
                @test isapprox(back.P_Pa, P; rtol=2e-8, atol=2e-4)
                @test isapprox(result.Z, P / (result.rho_mol_m3 * RGAS * T);
                               rtol=1e-12)
                @test isapprox(result.Sres_PT_J_mol_K,
                               result.Sres_J_mol_K + RGAS * log(result.Z);
                               rtol=1e-12, atol=1e-12)
                @test isapprox(result.Sres_PT_J_mol_K,
                               (result.Hres_J_mol - result.Gres_J_mol) / T;
                               rtol=1e-10, atol=1e-10)
            end
        end
    end
end

@testset "Zero density and dilute limit" begin
    p = parameters(["N2", "CH4"]; interaction=0.030)
    x = [0.3, 0.7]
    zero_state = pressure(350.0, 0.0, x, p)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = pressure(350.0, 1e-6, x, p)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-8)
    @test abs(dilute.Ares_J_mol) < 1e-4
end

@testset "Thermodynamic derivatives" begin
    p = parameters(["CH4", "propane"])
    T, P, x = 423.15, 8e6, [0.35, 0.65]
    result = state(T, P, x, p)
    @test result.converged
    if result.converged
        rho = result.rho_mol_m3
        drho = rho * 1e-4
        ap = pressure(T, rho + drho, x, p).Ares_J_mol / (RGAS * T)
        am = pressure(T, rho - drho, x, p).Ares_J_mol / (RGAS * T)
        z_from_energy = 1.0 + rho * (ap - am) / (2.0 * drho)
        @test isapprox(result.Z, z_from_energy; rtol=2e-7, atol=2e-8)

        dT = 0.002
        atp = pressure(T + dT, rho, x, p).Ares_J_mol / (RGAS * (T + dT))
        atm = pressure(T - dT, rho, x, p).Ares_J_mol / (RGAS * (T - dT))
        aT = (atp - atm) / (2.0 * dT)
        h_from_energy = RGAS * T * (result.Z - 1.0 - T * aT)
        @test isapprox(result.Hres_J_mol, h_from_energy; rtol=2e-6, atol=0.01)

        @test isapprox(sum(x .* result.lnphi),
                       result.Gres_J_mol / (RGAS * T);
                       rtol=1e-10, atol=1e-10)
    end
end

@testset "Component permutation and pure-component limit" begin
    p = parameters(["N2", "CH4"]; interaction=0.030)
    x = [0.25, 0.75]
    a = state(298.15, 8e6, x, p)
    permutation = [2, 1]
    b = evaluate_state(
        298.15, 8e6, x[permutation], p.m[permutation], p.sigma[permutation],
        p.epsilon[permutation], p.mass[permutation],
        p.kij[permutation, permutation], "stable")
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-8)
        @test isapprox(a.Hres_J_mol, b.Hres_J_mol; rtol=1e-8)
        @test isapprox(a.lnphi[permutation], b.lnphi; rtol=1e-8, atol=1e-10)
    end

    pure = parameters(["N2"])
    a = state(298.15, 8e6, [1.0], pure)
    b = state(298.15, 8e6, [1.0, 0.0], p)
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-8)
        @test isapprox(a.Ares_J_mol, b.Ares_J_mol; rtol=1e-8, atol=1e-9)
        @test isapprox(a.lnphi[1], b.lnphi[1]; rtol=1e-8, atol=1e-10)
        @test all(isfinite, b.lnphi)
    end
end

@testset "Subcritical branch selection" begin
    p = parameters(["CH4"])
    vapor = state(150.0, 1e5, [1.0], p, "vapor")
    liquid = state(150.0, 1e5, [1.0], p, "liquid")
    stable = state(150.0, 1e5, [1.0], p, "stable")
    @test vapor.converged && liquid.converged && stable.converged
    if vapor.converged && liquid.converged && stable.converged
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
        @test stable.Gres_J_mol <= min(liquid.Gres_J_mol, vapor.Gres_J_mol) + 1e-6
    end
end

@testset "Binary bubble closure" begin
    p = parameters(["propane", "hexane"])
    T, x = 300.0, [0.5, 0.5]
    bubble = bubble_point(T, x, p.m, p.sigma, p.epsilon, p.mass, p.kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test all(y -> y > 0.0, bubble.y_vapor)
        liquid = state(T, bubble.P_Pa, x, p, "liquid")
        vapor = state(T, bubble.P_Pa, bubble.y_vapor, p, "vapor")
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            residual = log.(x) .+ liquid.lnphi .-
                       log.(bubble.y_vapor) .- vapor.lnphi
            @test maximum(abs.(residual)) < 2e-7
            @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1e-7)
            @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1e-7)
        end
        lp = pressure(T, bubble.rho_liquid_mol_m3, x, p)
        vp = pressure(T, bubble.rho_vapor_mol_m3, bubble.y_vapor, p)
        @test isapprox(lp.P_Pa, bubble.P_Pa; rtol=2e-8, atol=2e-4)
        @test isapprox(vp.P_Pa, bubble.P_Pa; rtol=2e-8, atol=2e-4)
    end
end

@testset "Pure endpoint of binary bubble interface" begin
    p = parameters(["CH4", "propane"])
    T, x = 150.0, [1.0, 0.0]
    bubble = bubble_point(T, x, p.m, p.sigma, p.epsilon, p.mass, p.kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.y_vapor == x
        liquid = state(T, bubble.P_Pa, x, p, "liquid")
        vapor = state(T, bubble.P_Pa, x, p, "vapor")
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            @test abs(liquid.lnphi[1] - vapor.lnphi[1]) < 2e-7
        end
    end
end

@testset "Parameter generality and invalid inputs" begin
    arbitrary = evaluate_pressure(
        310.0, 1500.0, [0.3, 0.7], [0.85, 2.7], [3.2, 4.1],
        [110.0, 245.0], [0.0 -0.015; -0.015 0.0])
    @test arbitrary.converged
    @test isfinite(arbitrary.Ares_J_mol)

    p = parameters(["N2", "CH4"])
    @test_throws ArgumentError state(0.0, 1e5, [0.5, 0.5], p)
    @test_throws ArgumentError state(298.15, 0.0, [0.5, 0.5], p)
    @test_throws ArgumentError state(298.15, 1e5, [0.2, 0.2], p)
    @test_throws ArgumentError state(298.15, 1e5, [-0.1, 1.1], p)
    @test_throws ArgumentError state(298.15, 1e5, [0.5, 0.5], p, "unknown")
    @test_throws ArgumentError pressure(298.15, -1.0, [0.5, 0.5], p)
    @test_throws ArgumentError evaluate_pressure(
        298.15, 100.0, [0.5, 0.5], [1.0], p.sigma, p.epsilon, p.kij)
    @test_throws ArgumentError evaluate_pressure(
        298.15, 100.0, [0.5, 0.5], p.m, p.sigma, p.epsilon,
        [0.0 0.02; 0.03 0.0])
end