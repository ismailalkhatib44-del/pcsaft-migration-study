using Test
using TitanPCSAFT

const RGAS = TitanPCSAFT.R
const FIXTURES = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.2230, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.0300, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.1100, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.7700, mass=86.1754)
)

function parameters(names, interaction=0.0)
    rows = [FIXTURES[name] for name in names]
    n = length(rows)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = interaction
        kij[2, 1] = interaction
    end
    return (m=[r.m for r in rows],
            sigma=[r.sigma for r in rows],
            epsilon=[r.epsilon for r in rows],
            mass=[r.mass for r in rows], kij=kij)
end

state(T, P, x, p, phase="stable") =
    evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.mass, p.kij, phase)

pressure(T, rho, x, p) =
    evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, p.kij)

bubble(T, x, p) =
    bubble_point(T, x, p.m, p.sigma, p.epsilon, p.mass, p.kij)

@testset "Public reference states" begin
    specs = Any[
        (["N2"], 298.15, 1.0e6, [1.0], 0.0),
        (["N2"], 298.15, 1.0e7, [1.0], 0.0),
        (["CH4"], 298.15, 1.0e6, [1.0], 0.0),
        (["CH4"], 298.15, 1.0e7, [1.0], 0.0),
        (["propane"], 423.15, 1.0e6, [1.0], 0.0),
        (["propane"], 423.15, 1.0e7, [1.0], 0.0),
        (["n-hexane"], 548.15, 1.0e6, [1.0], 0.0),
        (["n-hexane"], 548.15, 1.0e7, [1.0], 0.0),
        (["N2", "CH4"], 298.15, 2.0e6, [0.50, 0.50], 0.03),
        (["N2", "CH4"], 298.15, 8.0e6, [0.25, 0.75], 0.03),
        (["N2", "CH4"], 298.15, 8.0e6, [0.50, 0.50], 0.03),
        (["N2", "CH4"], 298.15, 8.0e6, [0.75, 0.25], 0.03),
        (["CH4", "propane"], 423.15, 2.0e6, [0.50, 0.50], 0.0),
        (["CH4", "propane"], 423.15, 8.0e6, [0.25, 0.75], 0.0),
        (["CH4", "propane"], 423.15, 8.0e6, [0.50, 0.50], 0.0),
        (["CH4", "propane"], 423.15, 8.0e6, [0.75, 0.25], 0.0),
        (["propane", "n-hexane"], 548.15, 2.0e6, [0.50, 0.50], 0.0),
        (["propane", "n-hexane"], 548.15, 8.0e6, [0.25, 0.75], 0.0),
        (["propane", "n-hexane"], 548.15, 8.0e6, [0.50, 0.50], 0.0),
        (["propane", "n-hexane"], 548.15, 8.0e6, [0.75, 0.25], 0.0)
    ]
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))[2:end]
    @test length(lines) == length(specs) == 20
    for (line, spec) in zip(lines, specs)
        fields = split(line, ',')
        expected = parse.(Float64, fields[2:end])
        names, T, P, x, k = spec
        p = parameters(names, k)
        result = state(T, P, x, p)
        @testset "$(fields[1])" begin
            @test result.converged
            @test isapprox(result.rho_mol_m3, expected[1]; rtol=3.0e-4, atol=0.02)
            @test isapprox(result.rho_mass_kg_m3, expected[2]; rtol=3.0e-4, atol=0.015)
            @test isapprox(result.Z, expected[4]; rtol=2.0e-4, atol=6.0e-5)
            @test isapprox(result.Ares_J_mol, expected[5]; rtol=3.0e-4, atol=0.03)
            @test isapprox(result.Hres_J_mol, expected[6]; rtol=3.0e-4, atol=0.08)
            @test isapprox(result.Sres_J_mol_K, expected[7]; rtol=3.0e-4, atol=0.002)
            roundtrip = pressure(T, result.rho_mol_m3, x, p)
            @test isapprox(roundtrip.P_Pa, P; rtol=3.0e-8)
            @test isapprox(roundtrip.Ares_J_mol, result.Ares_J_mol; rtol=1.0e-12)
            @test isapprox(result.Hres_J_mol - T * result.Sres_J_mol_K,
                           result.Ares_J_mol + RGAS * T * (result.Z - 1.0);
                           rtol=2.0e-12, atol=1.0e-8)
            @test isapprox(sum(x .* result.lnphi),
                           result.Gres_J_mol / (RGAS * T);
                           rtol=2.0e-12, atol=1.0e-12)
        end
    end
end

@testset "Derivatives and thermodynamic identities" begin
    p = parameters(["N2", "CH4"], 0.03)
    T, P, x = 298.15, 2.0e6, [0.4, 0.6]
    s = state(T, P, x, p)
    rho = s.rho_mol_m3
    drho = rho * 1.0e-5
    ap = pressure(T, rho + drho, x, p).Ares_J_mol / (RGAS * T)
    am = pressure(T, rho - drho, x, p).Ares_J_mol / (RGAS * T)
    @test isapprox(rho * (ap - am) / (2.0 * drho), s.Z - 1.0;
                   rtol=2.0e-7, atol=1.0e-9)

    dt = 1.0e-3
    ap = pressure(T + dt, rho, x, p).Ares_J_mol / (RGAS * (T + dt))
    am = pressure(T - dt, rho, x, p).Ares_J_mol / (RGAS * (T - dt))
    h_reduced = -T * (ap - am) / (2.0 * dt) + s.Z - 1.0
    @test isapprox(h_reduced, s.Hres_J_mol / (RGAS * T);
                   rtol=2.0e-7, atol=1.0e-9)
    @test isapprox(s.Hres_J_mol - T * s.Sres_PT_J_mol_K, s.Gres_J_mol;
                   rtol=1.0e-12, atol=1.0e-8)

    # Differentiate total residual Helmholtz energy with respect to mole
    # numbers at fixed T,V. This independently checks composition derivatives.
    volume = 1.0 / rho
    dn = 1.0e-6
    for i in 1:2
        np = copy(x)
        nm = copy(x)
        np[i] += dn
        nm[i] -= dn
        nplus, nminus = sum(np), sum(nm)
        atotal_plus = nplus *
            pressure(T, nplus / volume, np ./ nplus, p).Ares_J_mol
        atotal_minus = nminus *
            pressure(T, nminus / volume, nm ./ nminus, p).Ares_J_mol
        mu = (atotal_plus - atotal_minus) / (2.0 * dn * RGAS * T)
        @test isapprox(mu, s.lnphi[i] + log(s.Z); rtol=2.0e-6, atol=2.0e-7)
    end
end

@testset "Limits, permutation, and validation" begin
    p = parameters(["N2", "CH4"], 0.03)
    zero_state = pressure(300.0, 0.0, [0.3, 0.7], p)
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = pressure(300.0, 1.0e-6, [0.3, 0.7], p)
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
    @test isapprox(dilute.P_Pa, RGAS * 300.0 * 1.0e-6; rtol=1.0e-8)

    x = [0.25, 0.75]
    original = state(298.15, 8.0e6, x, p)
    permuted = evaluate_state(298.15, 8.0e6, reverse(x), reverse(p.m),
        reverse(p.sigma), reverse(p.epsilon), reverse(p.mass),
        p.kij[[2, 1], [2, 1]], "stable")
    @test isapprox(original.rho_mol_m3, permuted.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(original.Hres_J_mol, permuted.Hres_J_mol; rtol=1.0e-10)
    @test all(isapprox.(original.lnphi, reverse(permuted.lnphi); atol=1.0e-10))

    @test_throws ArgumentError pressure(0.0, 100.0, x, p)
    @test_throws ArgumentError state(300.0, 0.0, x, p)
    @test_throws ArgumentError pressure(300.0, -1.0, x, p)
    @test_throws ArgumentError pressure(300.0, 100.0, [0.2, 0.2], p)
    @test_throws ArgumentError pressure(300.0, 100.0, [-0.1, 1.1], p)
    @test_throws ArgumentError state(300.0, 1.0e5, x, p, "unknown")
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 100.0, x, [1.0], p.sigma, p.epsilon, p.kij)
    bad_k = [0.0 0.03; 0.04 0.0]
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, x, p.m, p.sigma, p.epsilon, bad_k)
end

@testset "Titan phase branches and bubble points" begin
    p = parameters(["N2", "CH4"], 0.03)
    x = [0.2, 0.8]
    liquid = state(90.0, 1.5e5, x, p, "liquid")
    vapor = state(90.0, 1.5e5, x, p, "vapor")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    stable = state(90.0, 1.5e5, x, p, "stable")
    @test isapprox(stable.Gres_J_mol,
                   min(liquid.Gres_J_mol, vapor.Gres_J_mol);
                   atol=1.0e-6, rtol=1.0e-10)

    b = bubble(110.0, x, p)
    @test b.converged
    @test b.P_Pa > 0.0
    @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
    @test all(v -> 0.0 < v < 1.0, b.y_vapor)
    l = state(110.0, b.P_Pa, x, p, "liquid")
    v = state(110.0, b.P_Pa, b.y_vapor, p, "vapor")
    @test l.eta > v.eta
    @test maximum(abs.(log.(x) .+ l.lnphi .-
                       log.(b.y_vapor) .- v.lnphi)) < 2.0e-7
    @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-8)
    @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-8)

    endpoint = bubble(110.0, [0.0, 1.0], p)
    @test endpoint.y_vapor == [0.0, 1.0]
    le = state(110.0, endpoint.P_Pa, [0.0, 1.0], p, "liquid")
    ve = state(110.0, endpoint.P_Pa, [0.0, 1.0], p, "vapor")
    @test abs(le.lnphi[2] - ve.lnphi[2]) < 2.0e-7
    @test_throws ConvergenceError bubble(1000.0, [0.0, 1.0], p)
end