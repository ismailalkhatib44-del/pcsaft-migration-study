using Test
include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

# Compound labels and public identifiers occur only in validation fixtures.
const PARAMETERS = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, M=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.030, M=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, M=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, M=86.1754)
)

function fixture(names, x; interaction=0.0)
    values = [PARAMETERS[name] for name in names]
    n = length(names)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return (x=Float64.(x), m=[v.m for v in values],
            sigma=[v.sigma for v in values],
            epsilon=[v.epsilon for v in values],
            M=[v.M for v in values], kij=k)
end

function state(T, P, f, phase="stable")
    return evaluate_state(T, P, f.x, f.m, f.sigma,
                          f.epsilon, f.M, f.kij, phase)
end

function pressure(T, rho, f)
    return evaluate_pressure(T, rho, f.x, f.m,
                             f.sigma, f.epsilon, f.kij)
end

@testset "Frozen public reference states" begin
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))
    @test length(rows) == 21
    for row in rows[2:end]
        fields = split(row, ','; keepempty=true)
        @testset "$(fields[1])" begin
            T = parse(Float64, fields[2]) + 273.15
            P = parse(Float64, fields[3]) * 1.0e5
            x1 = parse(Float64, fields[4])
            names = isempty(fields[6]) ?
                    [fields[5]] : [fields[5], fields[6]]
            x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
            f = fixture(names, x; interaction=parse(Float64, fields[7]))
            s = state(T, P, f)
            @test s.converged
            if s.converged
                # Allow displayed rounding and differences from historical
                # gas/Avogadro constants; no expected value enters the EOS.
                @test isapprox(s.rho_mol_m3, parse(Float64, fields[8]);
                               atol=0.04, rtol=3.0e-4)
                @test isapprox(s.mass_density_kg_m3, parse(Float64, fields[9]);
                               atol=0.03, rtol=3.0e-4)
                @test isapprox(s.Z, parse(Float64, fields[10]);
                               atol=1.0e-4, rtol=3.0e-4)
                @test isapprox(s.Ares_J_mol, parse(Float64, fields[11]);
                               atol=0.04, rtol=5.0e-4)
                @test isapprox(s.Hres_J_mol, parse(Float64, fields[12]);
                               atol=0.25, rtol=8.0e-4)
                @test isapprox(s.Sres_J_mol_K, parse(Float64, fields[13]);
                               atol=0.003, rtol=8.0e-4)

                p = pressure(T, s.rho_mol_m3, f)
                @test p.converged
                @test isapprox(p.P_Pa, P; atol=1.0e-5, rtol=2.0e-9)
                @test isapprox(p.Ares_J_mol, s.Ares_J_mol;
                               atol=1.0e-8, rtol=1.0e-11)
                @test isapprox(P / (s.rho_mol_m3 * PCSAFT.R * T), s.Z;
                               rtol=2.0e-14)
                @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                               s.Gres_J_mol; atol=2.0e-8, rtol=1.0e-11)
                @test isapprox(sum(f.x .* s.lnphi),
                               s.Gres_J_mol / (PCSAFT.R * T);
                               atol=2.0e-12, rtol=1.0e-11)
                @test isapprox(s.Sres_TP_J_mol_K,
                               s.Sres_J_mol_K + PCSAFT.R * log(s.Z);
                               atol=2.0e-12, rtol=1.0e-12)
            end
        end
    end
end

@testset "Validation and zero-density limit" begin
    f = fixture(["CH4"], [1.0])
    @test_throws ArgumentError state(0.0, 1.0e5, f)
    @test_throws ArgumentError state(300.0, -1.0, f)
    @test_throws ArgumentError state(300.0, 1.0e5, f, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.7], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], [1.0, 2.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 2.0],
        [3.7, 3.6], [150.0, 200.0], [0.0 0.1; 0.2 0.0])

    p0 = pressure(300.0, 0.0, f)
    @test p0.converged
    @test p0.P_Pa == 0.0
    @test p0.Z == 1.0
    @test p0.Ares_J_mol == 0.0

    dilute = state(300.0, 1.0e-3, f, "vapor")
    @test dilute.converged
    if dilute.converged
        @test isapprox(dilute.Z, 1.0; atol=1.0e-9)
        @test abs(dilute.Ares_J_mol) < 1.0e-5
        @test maximum(abs, dilute.lnphi) < 1.0e-9
    end

    # m < 1 is valid, as illustrated by argon in the supplied paper.
    argon = evaluate_pressure(300.0, 1000.0, [1.0], [0.9285],
                              [3.4784], [122.23], zeros(1, 1))
    @test argon.converged
end

@testset "Permutation and component endpoints" begin
    f = fixture(["N2", "CH4"], [0.25, 0.75]; interaction=0.03)
    s = state(298.15, 8.0e6, f)
    reverse_f = (x=reverse(f.x), m=reverse(f.m),
                 sigma=reverse(f.sigma), epsilon=reverse(f.epsilon),
                 M=reverse(f.M), kij=f.kij[[2, 1], [2, 1]])
    t = state(298.15, 8.0e6, reverse_f)
    @test s.converged && t.converged
    if s.converged && t.converged
        @test isapprox(s.rho_mol_m3, t.rho_mol_m3; rtol=1.0e-10)
        @test isapprox(s.Hres_J_mol, t.Hres_J_mol; rtol=1.0e-10)
        @test all(isapprox.(s.lnphi, reverse(t.lnphi);
                            atol=1.0e-10, rtol=1.0e-10))
    end

    mixed_endpoint = fixture(["CH4", "propane"], [1.0, 0.0])
    pure = fixture(["CH4"], [1.0])
    a = state(300.0, 2.0e6, mixed_endpoint)
    b = state(300.0, 2.0e6, pure)
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-10)
        @test isapprox(a.Ares_J_mol, b.Ares_J_mol; rtol=1.0e-10)
        @test isapprox(a.lnphi[1], b.lnphi[1]; atol=1.0e-10)
    end
end

@testset "Thermodynamic derivative consistency" begin
    f = fixture(["CH4", "propane"], [0.4, 0.6])
    T = 350.0
    rho = 1500.0
    d = 1.0e-4 * rho
    p = pressure(T, rho, f)
    plus = pressure(T, rho + d, f)
    minus = pressure(T, rho - d, f)
    Z_derivative = 1.0 + rho *
        (plus.Ares_J_mol - minus.Ares_J_mol) /
        (2.0 * d * PCSAFT.R * T)
    @test isapprox(p.Z, Z_derivative; atol=2.0e-8, rtol=2.0e-6)

    s = state(T, p.P_Pa, f, "vapor")
    @test s.converged
    if s.converged
        dt = 0.001
        pp = pressure(T + dt, s.rho_mol_m3, f)
        pm = pressure(T - dt, s.rho_mol_m3, f)
        ap = pp.Ares_J_mol / (PCSAFT.R * (T + dt))
        am = pm.Ares_J_mol / (PCSAFT.R * (T - dt))
        aT = (ap - am) / (2.0 * dt)
        H_derivative = PCSAFT.R * T * (-T * aT + s.Z - 1.0)
        @test isapprox(s.Hres_J_mol, H_derivative;
                       atol=1.0e-5, rtol=2.0e-6)
    end
end

@testset "Source-style fixed-number-density illustration" begin
    # Original parame.inp was not supplied. Use the explicit frozen
    # N2/CH4 parameters at the number density shown in SUBROUTINE TEST.
    f = fixture(["N2", "CH4"], [0.4, 0.6]; interaction=0.03)
    rho = 0.00099912374 / PCSAFT.NUMBER_A3_PER_MOL_M3
    p = pressure(300.0, rho, f)
    @test p.converged
    @test p.P_Pa > 0.0
    s = state(300.0, p.P_Pa, f, "vapor")
    @test s.converged
    if s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=1.0e-8)
    end
end

@testset "Pure saturation and binary bubble closure" begin
    methane = fixture(["CH4"], [1.0])
    pure_bubble = bubble_point(150.0, methane.x, methane.m,
                              methane.sigma, methane.epsilon,
                              methane.M, methane.kij)
    @test pure_bubble.converged
    if pure_bubble.converged
        l = state(150.0, pure_bubble.P_Pa, methane, "liquid")
        v = state(150.0, pure_bubble.P_Pa, methane, "vapor")
        @test l.converged && v.converged
        @test l.rho_mol_m3 > v.rho_mol_m3
        @test isapprox(l.lnphi[1], v.lnphi[1]; atol=2.0e-8)
    end

    f = fixture(["propane", "n-hexane"], [0.5, 0.5])
    b = bubble_point(300.0, f.x, f.m, f.sigma, f.epsilon, f.M, f.kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test all(t -> t > 0.0, b.y_vapor)
        @test isapprox(sum(b.y_vapor), 1.0; atol=2.0e-15)
        @test maximum(abs, b.fugacity_log_residual) <= 1.0e-8
        l = state(300.0, b.P_Pa, f, "liquid")
        vf = (x=b.y_vapor, m=f.m, sigma=f.sigma,
              epsilon=f.epsilon, M=f.M, kij=f.kij)
        v = state(300.0, b.P_Pa, vf, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            residual = log.(f.x) .+ l.lnphi .-
                       log.(b.y_vapor) .- v.lnphi
            @test maximum(abs, residual) < 5.0e-8
            @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3;
                           rtol=1.0e-8)
            @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3;
                           rtol=1.0e-8)
        end
    end

    endpoint = fixture(["CH4", "propane"], [1.0, 0.0])
    e = bubble_point(150.0, endpoint.x, endpoint.m, endpoint.sigma,
                     endpoint.epsilon, endpoint.M, endpoint.kij)
    @test e.converged
    if e.converged && pure_bubble.converged
        @test e.y_vapor == [1.0, 0.0]
        @test isapprox(e.P_Pa, pure_bubble.P_Pa; rtol=1.0e-10)
    end
end