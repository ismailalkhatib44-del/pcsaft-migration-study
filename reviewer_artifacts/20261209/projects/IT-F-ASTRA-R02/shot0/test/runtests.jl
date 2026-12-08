using Test
using TitanPCSAFT

const PARAMS = Dict(
    "N2" => (1.2414, 3.2992, 89.223, 28.0134),
    "CH4" => (1.0000, 3.7039, 150.030, 16.0425),
    "propane" => (2.0020, 3.6184, 208.110, 44.0956),
    "n-hexane" => (3.0576, 3.7983, 236.770, 86.1754)
)

@testset "Supplied public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        c = split(line, ','; keepempty = true)
        names = isempty(c[3]) ? [String(c[2])] : [String(c[2]), String(c[3])]
        n = length(names)
        par = [PARAMS[name] for name in names]
        m = [p[1] for p in par]
        sig = [p[2] for p in par]
        e = [p[3] for p in par]
        mass = [p[4] for p in par]
        T, P, x1, rho0, Z0, A0, H0, S0 = parse.(Float64, c[4:11])
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        k = zeros(n, n)
        if n == 2 && names == ["N2", "CH4"]
            k[1, 2] = k[2, 1] = 0.03
        end
        @testset "$(c[1])" begin
            s = evaluate_state(T, P, x, m, sig, e, mass, k, "stable")
            @test s.converged
            if s.converged
                # Published GUI outputs are rounded and are an external
                # implementation comparison, not machine-precision fixtures.
                @test isapprox(s.rho_mol_m3, rho0; rtol = 2e-3, atol = 0.02)
                @test isapprox(s.Z, Z0; rtol = 2e-3, atol = 7e-5)
                @test isapprox(s.Ares_J_mol, A0; rtol = 3e-3, atol = 0.03)
                @test isapprox(s.Hres_J_mol, H0; rtol = 3e-3, atol = 0.10)
                @test isapprox(s.Sres_J_mol_K, S0; rtol = 5e-3, atol = 0.001)
                p = evaluate_pressure(T, s.rho_mol_m3, x, m, sig, e, k)
                @test p.converged
                @test isapprox(p.P_Pa, P; rtol = 2e-8)
                @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol = 2e-12)
                @test isapprox(sum(x .* s.lnphi) * R * T,
                               s.Gres_J_mol; rtol = 2e-10, atol = 1e-8)
            end
        end
    end
end

@testset "Thermodynamic identities and limits" begin
    T = 298.15
    rho = 1200.0
    x = [0.3, 0.7]
    m = [1.2414, 1.0]
    sig = [3.2992, 3.7039]
    e = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    k = [0.0 0.03; 0.03 0.0]
    p = evaluate_pressure(T, rho, x, m, sig, e, k)
    hrho = rho * 1e-4
    am = evaluate_pressure(T, rho - hrho, x, m, sig, e, k).Ares_J_mol
    ap = evaluate_pressure(T, rho + hrho, x, m, sig, e, k).Ares_J_mol
    p_from_A = rho * R * T + rho^2 * (ap - am) / (2.0 * hrho)
    @test isapprox(p.P_Pa, p_from_A; rtol = 2e-7)

    s = evaluate_state(T, p.P_Pa, x, m, sig, e, mass, k, "stable")
    @test s.converged
    @test isapprox(s.rho_mol_m3, rho; rtol = 2e-8)
    hT = T * 1e-4
    amT = evaluate_pressure(T - hT, rho, x, m, sig, e, k).Ares_J_mol
    apT = evaluate_pressure(T + hT, rho, x, m, sig, e, k).Ares_J_mol
    dAdT = (apT - amT) / (2.0 * hT)
    @test isapprox(s.Sres_J_mol_K, -dAdT; rtol = 2e-6, atol = 1e-8)
    @test isapprox(s.Hres_J_mol,
                   p.Ares_J_mol - T * dAdT + (p.Z - 1.0) * R * T;
                   rtol = 2e-6)
    @test isapprox(s.Sres_TP_J_mol_K,
                   s.Sres_J_mol_K + R * log(s.Z); atol = 1e-12)
    @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                   s.Gres_J_mol; atol = 1e-8)

    rev = [2, 1]
    sr = evaluate_state(T, p.P_Pa, x[rev], m[rev], sig[rev], e[rev],
                        mass[rev], k[rev, rev], "stable")
    @test sr.converged
    @test isapprox(sr.rho_mol_m3, s.rho_mol_m3; rtol = 1e-10)
    @test isapprox(sr.lnphi[rev], s.lnphi; rtol = 1e-9, atol = 1e-11)
    @test isapprox(s.rho_mass_kg_m3, s.rho_mol_m3 * sum(x .* mass) / 1000.0;
                   rtol = 1e-14)

    zero_rho = evaluate_pressure(T, 0.0, x, m, sig, e, k)
    @test zero_rho.converged
    @test zero_rho.P_Pa == 0.0
    @test zero_rho.Z == 1.0
    @test zero_rho.Ares_J_mol == 0.0

    dilute = evaluate_pressure(T, 1e-8, x, m, sig, e, k)
    @test isapprox(dilute.Z, 1.0; atol = 1e-10)
    @test isapprox(dilute.P_Pa, 1e-8 * R * T; rtol = 1e-10)

    binary_limit = evaluate_state(T, 1e6, [1.0, 0.0], m, sig, e, mass, k, "stable")
    pure = evaluate_state(T, 1e6, [1.0], m[1:1], sig[1:1], e[1:1],
                          mass[1:1], zeros(1, 1), "stable")
    @test binary_limit.converged && pure.converged
    @test isapprox(binary_limit.rho_mol_m3, pure.rho_mol_m3; rtol = 1e-10)
    @test isapprox(binary_limit.lnphi[1], pure.lnphi[1]; atol = 1e-10)
end

@testset "Cryogenic source example and binary equilibrium" begin
    m = [1.2414, 1.0]
    sig = [3.2992, 3.7039]
    e = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    k = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    l = evaluate_state(90.0, 1.5e5, x, m, sig, e, mass, k, "liquid")
    v = evaluate_state(90.0, 1.5e5, x, m, sig, e, mass, k, "vapor")
    @test l.converged && v.converged
    @test l.rho_mol_m3 > v.rho_mol_m3

    b = bubble_point(110.0, x, m, sig, e, mass, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol = 2e-15)
        @test all(y -> 0.0 < y < 1.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        pl = evaluate_pressure(110.0, b.rho_liquid_mol_m3, x, m, sig, e, k)
        pv = evaluate_pressure(110.0, b.rho_vapor_mol_m3,
                               b.y_vapor, m, sig, e, k)
        @test isapprox(pl.P_Pa, b.P_Pa; rtol = 2e-8)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol = 2e-8)
        sl = evaluate_state(110.0, b.P_Pa, x, m, sig, e, mass, k, "liquid")
        sv = evaluate_state(110.0, b.P_Pa, b.y_vapor,
                            m, sig, e, mass, k, "vapor")
        @test sl.converged && sv.converged
        residual = log.(x) .+ sl.lnphi .- log.(b.y_vapor) .- sv.lnphi
        @test maximum(abs, residual) < 2e-7
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sig, e, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end

@testset "Input validation" begin
    m, sig, e = [1.0], [3.7039], [150.03]
    k = zeros(1, 1)
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, sig, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sig, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.9], m, sig, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], [0.0], sig, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], m, sig, e,
                                                 ones(1, 1))
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0], m, sig, e,
                                              [16.0425], k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, sig, e,
                                              [16.0425], k, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
        [1.0, 1.2], [3.7, 3.3], [150.0, 90.0], [0.0 0.03; 0.01 0.0])
end