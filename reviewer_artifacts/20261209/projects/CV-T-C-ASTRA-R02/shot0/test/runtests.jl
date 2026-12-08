using Test
using TitanPCSAFT

const COMPONENTS = Dict(
    "N2" => (1.2414, 3.2992, 89.223, 28.0134),
    "CH4" => (1.0, 3.7039, 150.030, 16.0425),
    "propane" => (2.0020, 3.6184, 208.110, 44.0956),
    "hexane" => (3.0576, 3.7983, 236.770, 86.1754),
)

function fixture(system)
    names = split(system, '_')
    rows = [COMPONENTS[String(name)] for name in names]
    m = [r[1] for r in rows]
    sigma = [r[2] for r in rows]
    energy = [r[3] for r in rows]
    mass = [r[4] for r in rows]
    k = zeros(length(rows), length(rows))
    if system == "N2_CH4"
        k[1, 2] = k[2, 1] = 0.030
    end
    return m, sigma, energy, mass, k
end

@testset "Twenty supplied rounded public states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        fields = split(line, ',')
        system = String(fields[1])
        T, P, x1, rho_ref, Z_ref, A_ref, H_ref, S_ref =
            parse.(Float64, fields[2:end])
        m, sigma, energy, mass, k = fixture(system)
        x = length(m) == 1 ? [1.0] : [x1, 1 - x1]
        s = evaluate_state(T, P, x, m, sigma, energy, mass, k, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho_ref; rtol=5.0e-4, atol=0.02)
        @test isapprox(s.Z, Z_ref; rtol=3.0e-4, atol=8.0e-5)
        @test isapprox(s.Ares_J_mol, A_ref; rtol=3.0e-3, atol=0.10)
        @test isapprox(s.Hres_J_mol, H_ref; rtol=3.0e-3, atol=0.5)
        @test isapprox(s.Sres_J_mol_K, S_ref; rtol=3.0e-3, atol=0.005)
        p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, energy, k)
        @test p.converged
        @test isapprox(p.P_Pa, P; rtol=3.0e-8, atol=1.0e-5)
        @test isapprox(s.Gres_J_mol, sum(x .* s.lnphi) * R * T;
                       rtol=1.0e-10, atol=1.0e-9)
    end
end

@testset "Independent thermodynamic identities" begin
    m, sigma, energy, mass, k = fixture("N2_CH4")
    x = [0.3, 0.7]
    T, P = 298.15, 8.0e6
    s = evaluate_state(T, P, x, m, sigma, energy, mass, k, "stable")
    rho = s.rho_mol_m3
    drho = rho * 1.0e-5
    ap = evaluate_pressure(T, rho + drho, x, m, sigma, energy, k).Ares_J_mol
    am = evaluate_pressure(T, rho - drho, x, m, sigma, energy, k).Ares_J_mol
    @test isapprox(s.Z - 1, rho * (ap - am) / (2 * drho * R * T);
                   rtol=2.0e-7, atol=1.0e-8)

    dT = T * 1.0e-5
    atp = evaluate_pressure(T + dT, rho, x, m, sigma, energy, k).Ares_J_mol
    atm = evaluate_pressure(T - dT, rho, x, m, sigma, energy, k).Ares_J_mol
    @test isapprox(s.Sres_J_mol_K, -(atp - atm) / (2 * dT);
                   rtol=2.0e-7, atol=1.0e-8)
    @test isapprox(s.Hres_J_mol,
                   s.Ares_J_mol + T * s.Sres_J_mol_K + R * T * (s.Z - 1);
                   rtol=1.0e-12, atol=1.0e-9)
    @test isapprox(s.Gres_J_mol,
                   s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
                   rtol=1.0e-12, atol=1.0e-9)

    dx = 1.0e-5
    sp = evaluate_state(T, P, [x[1] + dx, x[2] - dx],
                        m, sigma, energy, mass, k, "stable")
    sm = evaluate_state(T, P, [x[1] - dx, x[2] + dx],
                        m, sigma, energy, mass, k, "stable")
    dlnphi = (sp.lnphi .- sm.lnphi) ./ (2 * dx)
    @test abs(sum(x .* dlnphi)) < 2.0e-6

    permutation = [2, 1]
    reversed = evaluate_state(T, P, x[permutation], m[permutation],
                              sigma[permutation], energy[permutation],
                              mass[permutation], k[permutation, permutation], "stable")
    @test isapprox(reversed.rho_mol_m3, rho; rtol=1.0e-10)
    @test isapprox(reversed.lnphi, s.lnphi[permutation]; rtol=1.0e-9, atol=1.0e-10)

    zero_state = evaluate_pressure(T, 0.0, x, m, sigma, energy, k)
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_state(T, 0.01, x, m, sigma, energy, mass, k, "vapor")
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
    @test maximum(abs.(dilute.lnphi)) < 1.0e-8
end

@testset "Liquid, vapor, and binary equilibrium" begin
    m, sigma, energy, mass, k = fixture("N2_CH4")
    T, P, x = 110.0, 1.0e5, [0.2, 0.8]
    liquid = evaluate_state(T, P, x, m, sigma, energy, mass, k, "liquid")
    vapor = evaluate_state(T, P, x, m, sigma, energy, mass, k, "vapor")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3

    b = bubble_point(T, x, m, sigma, energy, mass, k)
    @test b.converged
    if b.converged
        @test abs(sum(b.y_vapor) - 1) < 1.0e-14
        @test all(v -> 0 <= v <= 1, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        L = evaluate_state(T, b.P_Pa, x, m, sigma, energy, mass, k, "liquid")
        V = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, energy, mass, k, "vapor")
        @test maximum(abs.(log.(x) .+ L.lnphi .- log.(b.y_vapor) .- V.lnphi)) < 1.0e-6
        @test isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-8)
        @test isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-8)
    end

    endpoint = bubble_point(T, [0.0, 1.0], m, sigma, energy, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        L = evaluate_state(T, endpoint.P_Pa, [0.0, 1.0],
                           m, sigma, energy, mass, k, "liquid")
        V = evaluate_state(T, endpoint.P_Pa, [0.0, 1.0],
                           m, sigma, energy, mass, k, "vapor")
        @test abs(L.lnphi[2] - V.lnphi[2]) < 1.0e-6
    end
end

@testset "Input errors" begin
    m, sigma, energy, mass, k = fixture("N2_CH4")
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [0.5, 0.5], m, sigma, energy, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [0.5, 0.5], m, sigma, energy, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.2, 0.2], m, sigma, energy, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.1, 1.1], m, sigma, energy, k)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, [1.0], m, sigma, energy, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
                                                m, sigma, energy, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [0.5, 0.5],
                                            m, sigma, energy, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [0.5, 0.5],
                                            m, sigma, energy, mass, k, "unknown")
end