using Test
using TOML
using TitanPCSAFT

const RGAS = 8.31446261815324

# Validation fixtures only. The production module has no component database.
const COMPONENTS = Dict(
    "N2" => (M=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    "CH4" => (M=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    "propane" => (M=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    "n-hexane" => (M=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770),
)

function parameters(names, interaction=0.0)
    rows = [COMPONENTS[name] for name in names]
    n = length(rows)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = interaction
        kij[2, 1] = interaction
    end
    (
        m=[p.m for p in rows],
        sigma=[p.sigma for p in rows],
        epsilon=[p.epsilon for p in rows],
        mass=[p.M for p in rows],
        kij=kij,
    )
end

function state(T, P, x, p, phase="stable")
    evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.mass, p.kij, phase)
end

function pressure(T, rho, x, p)
    evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, p.kij)
end

@testset "Submission manifest" begin
    root = dirname(@__DIR__)
    manifest = TOML.parsefile(joinpath(root, "submission.toml"))
    @test manifest["entry_file"] == "src/TitanPCSAFT.jl"
    @test manifest["module_name"] == "TitanPCSAFT"
    @test isfile(joinpath(root, manifest["entry_file"]))
    for field in ("state_function", "pressure_function", "bubble_function")
        @test isdefined(TitanPCSAFT, Symbol(manifest[field]))
    end
end

@testset "Frozen public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    @test length(lines) - 1 == 20
    for line in lines[2:end]
        row = split(line, ','; keepempty=true)
        @testset "$(row[1])" begin
            T = parse(Float64, row[2])
            P = parse(Float64, row[3])
            first_fraction = parse(Float64, row[4])
            names = isempty(row[6]) ? [row[5]] : [row[5], row[6]]
            x = length(names) == 1 ? [1.0] :
                [first_fraction, 1.0 - first_fraction]
            p = parameters(names, parse(Float64, row[7]))
            expected = parse.(Float64, row[8:12])
            s = state(T, P, x, p)
            @test s.converged
            if s.converged
                # The frozen public table contains displayed rounded values.
                @test isapprox(s.rho_mol_m3, expected[1]; rtol=5.0e-5, atol=0.02)
                @test isapprox(s.Z, expected[2]; rtol=0.0, atol=1.0e-4)
                @test isapprox(s.Ares_J_mol, expected[3]; rtol=5.0e-5, atol=0.03)
                @test isapprox(s.Hres_J_mol, expected[4]; rtol=2.0e-4, atol=0.3)
                @test isapprox(s.Sres_J_mol_K, expected[5]; rtol=3.0e-4, atol=0.004)
                q = pressure(T, s.rho_mol_m3, x, p)
                @test q.converged
                @test isapprox(q.P_Pa, P; rtol=3.0e-7)
                @test isapprox(s.Z, P / (s.rho_mol_m3 * RGAS * T); rtol=3.0e-7)
                @test isapprox(
                    s.Sres_PT_J_mol_K,
                    s.Sres_J_mol_K + RGAS * log(s.Z);
                    rtol=1.0e-12, atol=1.0e-12,
                )
                @test isapprox(
                    sum(x .* s.lnphi),
                    s.Ares_J_mol / (RGAS * T) + s.Z - 1.0 - log(s.Z);
                    rtol=1.0e-10, atol=1.0e-10,
                )
            end
        end
    end
end

@testset "Thermodynamic derivatives" begin
    p = parameters(["N2", "CH4"], 0.03)
    x = [0.4, 0.6]
    T = 298.15
    s = state(T, 8.0e6, x, p)
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        drho = rho * 1.0e-4
        plus = pressure(T, rho + drho, x, p)
        minus = pressure(T, rho - drho, x, p)
        @test plus.converged && minus.converged
        za = 1.0 + rho * (plus.Ares_J_mol - minus.Ares_J_mol) /
            (2.0 * drho * RGAS * T)
        @test isapprox(za, s.Z; rtol=2.0e-7, atol=2.0e-7)

        dt = T * 1.0e-5
        plusT = pressure(T + dt, rho, x, p)
        minusT = pressure(T - dt, rho, x, p)
        derivative = (
            plusT.Ares_J_mol / (RGAS * (T + dt)) -
            minusT.Ares_J_mol / (RGAS * (T - dt))
        ) / (2.0 * dt)
        hcheck = RGAS * T * (-T * derivative + s.Z - 1.0)
        @test isapprox(hcheck, s.Hres_J_mol; rtol=2.0e-7, atol=0.003)

        svcheck = (s.Hres_J_mol - s.Ares_J_mol) / T - RGAS * (s.Z - 1.0)
        @test isapprox(svcheck, s.Sres_J_mol_K; rtol=1.0e-11, atol=1.0e-11)

        # Independent extensive Helmholtz derivative: vary component mole
        # amounts at fixed volume, allowing both density and fractions to change.
        volume = 1.0 / rho
        delta = 1.0e-5
        for k in 1:2
            np = copy(x)
            nm = copy(x)
            np[k] += delta
            nm[k] -= delta
            totalp = sum(np)
            totalm = sum(nm)
            ap = pressure(T, totalp / volume, np / totalp, p)
            am = pressure(T, totalm / volume, nm / totalm, p)
            mucheck = (
                totalp * ap.Ares_J_mol / (RGAS * T) -
                totalm * am.Ares_J_mol / (RGAS * T)
            ) / (2.0 * delta)
            @test isapprox(
                mucheck, s.lnphi[k] + log(s.Z);
                rtol=2.0e-6, atol=2.0e-6,
            )
        end
    end
end

@testset "Parameterization and component order" begin
    p = parameters(["N2", "CH4"], 0.03)
    s = state(298.15, 8.0e6, [0.25, 0.75], p)
    reversed = parameters(["CH4", "N2"], 0.03)
    t = state(298.15, 8.0e6, [0.75, 0.25], reversed)
    @test s.converged && t.converged
    if s.converged && t.converged
        @test isapprox(s.rho_mol_m3, t.rho_mol_m3; rtol=1.0e-10)
        @test isapprox(s.Ares_J_mol, t.Ares_J_mol; rtol=1.0e-10)
        @test isapprox(s.Hres_J_mol, t.Hres_J_mol; rtol=1.0e-10)
        @test isapprox(s.lnphi, reverse(t.lnphi); rtol=1.0e-9, atol=1.0e-10)
    end

    pure = parameters(["CH4"])
    endpoint = state(298.15, 1.0e6, [0.0, 1.0], p)
    reference = state(298.15, 1.0e6, [1.0], pure)
    @test endpoint.converged && reference.converged
    if endpoint.converged && reference.converged
        @test isapprox(endpoint.rho_mol_m3, reference.rho_mol_m3; rtol=1.0e-10)
        @test isapprox(endpoint.lnphi[2], reference.lnphi[1]; atol=1.0e-10)
    end

    # An explicit synthetic parameter set exercises m < 1 and zero attraction.
    hard = evaluate_pressure(300.0, 1000.0, [1.0], [0.9], [3.4], [0.0], zeros(1, 1))
    @test hard.converged
    @test hard.Z > 1.0
    @test hard.Ares_J_mol > 0.0

    zero = pressure(298.15, 0.0, [1.0], pure)
    @test zero.converged && zero.Z == 1.0 && zero.P_Pa == 0.0
    dilute = state(298.15, 0.01, [1.0], pure, "vapor")
    @test dilute.converged
    if dilute.converged
        @test abs(dilute.Z - 1.0) < 1.0e-7
        @test maximum(abs, dilute.lnphi) < 1.0e-7
        @test abs(dilute.Hres_J_mol) < 1.0e-4
    end
end

@testset "Cryogenic branches and bubble points" begin
    p = parameters(["N2", "CH4"], 0.03)
    x = [0.2, 0.8]
    liquid = state(110.0, 1.5e5, x, p, "liquid")
    vapor = state(110.0, 1.5e5, x, p, "vapor")
    selected = state(110.0, 1.5e5, x, p, "stable")
    @test liquid.converged && vapor.converged && selected.converged
    if liquid.converged && vapor.converged && selected.converged
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
        g_l = sum(x .* liquid.lnphi)
        g_v = sum(x .* vapor.lnphi)
        @test isapprox(sum(x .* selected.lnphi), min(g_l, g_v); atol=1.0e-8)
    end

    bubble = bubble_point(110.0, x, p.m, p.sigma, p.epsilon, p.mass, p.kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test all(v -> 0.0 < v < 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = state(110.0, bubble.P_Pa, x, p, "liquid")
        v = state(110.0, bubble.P_Pa, bubble.y_vapor, p, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            residual = log.(x) .+ l.lnphi .- log.(bubble.y_vapor) .- v.lnphi
            @test maximum(abs, residual) < 2.0e-6
        end
    end

    pure = parameters(["CH4"])
    sat = bubble_point(110.0, [1.0], pure.m, pure.sigma,
        pure.epsilon, pure.mass, pure.kij)
    @test sat.converged
    if sat.converged
        @test sat.rho_liquid_mol_m3 > sat.rho_vapor_mol_m3
        l = state(110.0, sat.P_Pa, [1.0], pure, "liquid")
        v = state(110.0, sat.P_Pa, [1.0], pure, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            @test abs(l.lnphi[1] - v.lnphi[1]) < 2.0e-6
        end
    end

    endpoint = bubble_point(110.0, [0.0, 1.0],
        p.m, p.sigma, p.epsilon, p.mass, p.kij)
    @test endpoint.converged
    if endpoint.converged && sat.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test isapprox(endpoint.P_Pa, sat.P_Pa; rtol=1.0e-7)
    end
    absent = bubble_point(400.0, [1.0],
        pure.m, pure.sigma, pure.epsilon, pure.mass, pure.kij)
    @test !absent.converged
end

@testset "Input rejection and failure reporting" begin
    p = parameters(["N2", "CH4"], 0.03)
    x = [0.2, 0.8]
    @test_throws ArgumentError state(0.0, 1.0e5, x, p)
    @test_throws ArgumentError state(100.0, 0.0, x, p)
    @test_throws ArgumentError state(NaN, 1.0e5, x, p)
    @test_throws ArgumentError state(100.0, 1.0e5, [-0.1, 1.1], p)
    @test_throws ArgumentError state(100.0, 1.0e5, [0.2, 0.7], p)
    @test_throws ArgumentError state(100.0, 1.0e5, x, p, "gas")
    @test_throws ArgumentError pressure(100.0, -1.0, x, p)
    @test_throws ArgumentError evaluate_pressure(
        100.0, 10.0, x, [1.0], p.sigma, p.epsilon, p.kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        100.0, 10.0, x, p.m, p.sigma, p.epsilon, [0.0 0.02; 0.03 0.0],
    )
    @test_throws ArgumentError evaluate_pressure(
        100.0, 10.0, [1.0], [0.0], [3.0], [100.0], zeros(1, 1),
    )
    @test_throws ArgumentError evaluate_state(
        100.0, 1.0e5, x, p.m, p.sigma, p.epsilon, [28.0], p.kij, "stable",
    )
    outside = pressure(100.0, 1.0e9, x, p)
    @test !outside.converged
    @test !isempty(outside.message)
end