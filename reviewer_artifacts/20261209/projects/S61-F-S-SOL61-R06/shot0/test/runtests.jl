using Test
using PCSAFT

const PARAMETERS = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function inputs(names, x, interaction)
    rows = [PARAMETERS[name] for name in names]
    n = length(rows)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = kij[2, 1] = interaction
    end
    return (x=x, m=[r.m for r in rows], sigma=[r.sigma for r in rows],
            epsilon=[r.epsilon for r in rows], mass=[r.mass for r in rows],
            kij=kij)
end

@testset "Public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        row = split(line, ',')
        names = isempty(row[3]) ? [row[2]] : [row[2], row[3]]
        T, P, x1, interaction = parse.(Float64, row[4:7])
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        p = inputs(names, x, interaction)
        expected_rho, expected_Z, expected_A, expected_H, expected_S =
            parse.(Float64, row[8:12])
        s = evaluate_state(T, P, p.x, p.m, p.sigma, p.epsilon, p.mass,
                           p.kij, "stable")
        @testset "$(row[1])" begin
            @test s.converged
            @test isapprox(s.rho_mol_m3, expected_rho; rtol=5e-4, atol=0.03)
            @test isapprox(s.Z, expected_Z; rtol=4e-4, atol=6e-5)
            @test isapprox(s.Ares_J_mol, expected_A; rtol=2e-3, atol=0.05)
            @test isapprox(s.Hres_J_mol, expected_H; rtol=2e-3, atol=0.5)
            @test isapprox(s.Sres_J_mol_K, expected_S; rtol=5e-3, atol=0.02)
            @test isapprox(s.Z, P / (s.rho_mol_m3 * R * T); rtol=1e-12)
            @test isapprox(sum(p.x .* s.lnphi),
                s.Ares_J_mol / (R * T) + s.Z - 1 - log(s.Z);
                atol=2e-11)
            @test isapprox(s.Sres_TP_J_mol_K,
                s.Sres_J_mol_K + R * log(s.Z); atol=2e-12)
        end
    end
end

@testset "Helmholtz derivative consistency" begin
    p = inputs(["CH4", "propane"], [0.4, 0.6], 0.015)
    T, rho = 350.0, 2000.0
    h = rho * 1e-4
    aplus = evaluate_pressure(T, rho + h, p.x, p.m, p.sigma, p.epsilon, p.kij)
    aminus = evaluate_pressure(T, rho - h, p.x, p.m, p.sigma, p.epsilon, p.kij)
    center = evaluate_pressure(T, rho, p.x, p.m, p.sigma, p.epsilon, p.kij)
    da = (aplus.Ares_J_mol - aminus.Ares_J_mol) / (2h * R * T)
    @test isapprox(center.Z - 1, rho * da; rtol=2e-6, atol=1e-7)
    s = evaluate_state(T, center.P_Pa, p.x, p.m, p.sigma, p.epsilon,
                       p.mass, p.kij, "stable")
    @test s.converged
    dt = T * 1e-4
    rho_s = s.rho_mol_m3
    tp = evaluate_pressure(T + dt, rho_s, p.x, p.m, p.sigma, p.epsilon, p.kij)
    tm = evaluate_pressure(T - dt, rho_s, p.x, p.m, p.sigma, p.epsilon, p.kij)
    aT = (tp.Ares_J_mol / (R * (T + dt)) -
          tm.Ares_J_mol / (R * (T - dt))) / (2dt)
    @test isapprox(s.Hres_J_mol, R * T * (-T * aT + s.Z - 1);
                   rtol=3e-6, atol=0.002)
    @test isapprox(s.Sres_J_mol_K,
                   -R * T * aT - s.Ares_J_mol / T;
                   rtol=3e-6, atol=2e-5)
    z = evaluate_pressure(T, 0.0, p.x, p.m, p.sigma, p.epsilon, p.kij)
    @test z.converged && z.P_Pa == 0.0 && z.Z == 1.0 && z.Ares_J_mol == 0.0
end

function check_bubble(T, p)
    b = bubble_point(T, p.x, p.m, p.sigma, p.epsilon, p.mass, p.kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=2e-15)
        @test all(z -> z >= 0.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        pl = evaluate_pressure(T, b.rho_liquid_mol_m3, p.x, p.m,
                               p.sigma, p.epsilon, p.kij)
        pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor, p.m,
                               p.sigma, p.epsilon, p.kij)
        @test isapprox(pl.P_Pa, b.P_Pa; rtol=2e-7, atol=0.005)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol=2e-7, atol=0.005)
        l = evaluate_state(T, b.P_Pa, p.x, p.m, p.sigma, p.epsilon,
                           p.mass, p.kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, p.m, p.sigma, p.epsilon,
                           p.mass, p.kij, "vapor")
        @test l.converged && v.converged
        for i in eachindex(p.x)
            if p.x[i] > 0.0
                @test abs(log(p.x[i]) + l.lnphi[i] -
                          log(b.y_vapor[i]) - v.lnphi[i]) < 2e-6
            end
        end
    end
    return b
end

@testset "Bubble points and density branches" begin
    identical = inputs(["CH4", "CH4"], [0.35, 0.65], 0.0)
    b = check_bubble(150.0, identical)
    if b.converged
        @test isapprox(b.y_vapor, identical.x; atol=2e-7)
        P = b.P_Pa / 2
        v = evaluate_state(150.0, P, identical.x, identical.m, identical.sigma,
                           identical.epsilon, identical.mass, identical.kij, "vapor")
        l = evaluate_state(150.0, P, identical.x, identical.m, identical.sigma,
                           identical.epsilon, identical.mass, identical.kij, "liquid")
        s = evaluate_state(150.0, P, identical.x, identical.m, identical.sigma,
                           identical.epsilon, identical.mass, identical.kij, "stable")
        @test v.converged && l.converged && s.converged
        @test v.rho_mol_m3 < l.rho_mol_m3
        @test isapprox(s.rho_mol_m3, v.rho_mol_m3; rtol=1e-8)
    end
    check_bubble(330.0, inputs(["propane", "n-hexane"], [0.4, 0.6], 0.0))
    check_bubble(150.0, inputs(["CH4", "propane"], [1.0, 0.0], 0.0))
    above = bubble_point(1000.0, identical.x, identical.m, identical.sigma,
                         identical.epsilon, identical.mass, identical.kij)
    @test !above.converged
end

@testset "Input validation" begin
    @test_throws DomainError evaluate_pressure(0.0, 100.0, [1.0], [1.0],
                                              [3.7], [150.0], zeros(1, 1))
    @test_throws DomainError evaluate_pressure(300.0, -1.0, [1.0], [1.0],
                                              [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.8], [1.0],
                                                 [3.7], [150.0], zeros(1, 1))
    @test_throws DimensionMismatch evaluate_pressure(300.0, 100.0, [1.0], [1.0],
                                                      [3.7, 3.8], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5, 0.5],
        [1.0, 2.0], [3.7, 3.8], [150.0, 200.0], [0.0 0.1; 0.2 0.0])
    @test_throws DomainError evaluate_state(300.0, -1.0, [1.0], [1.0],
        [3.7], [150.0], [16.0], zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], [1.0],
        [3.7], [150.0], [16.0], zeros(1, 1), "unknown")
end