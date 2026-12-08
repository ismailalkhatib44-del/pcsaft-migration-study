using Test
using PCSAFT

const COMPONENTS = Dict(
    "N2" => (M=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    "CH4" => (M=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    "propane" => (M=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    "n-hexane" => (M=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
)

function parameters(ids, interaction=0.0)
    c = [COMPONENTS[String(id)] for id in ids]
    n = length(c)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    (m=[v.m for v in c], sigma=[v.sigma for v in c],
     epsilon=[v.epsilon for v in c], M=[v.M for v in c], kij=k)
end

state(T, P, x, p, phase="stable") =
    evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.M, p.kij, phase)

pressure(T, rho, x, p) =
    evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, p.kij)

@testset "Public reference states" begin
    rows = readlines(joinpath(@__DIR__, "reference.csv"))
    @test length(rows) == 21
    for line in rows[2:end]
        f = split(line, ','; keepempty=true)
        @testset "$(f[1])" begin
            T, P, x1 = parse.(Float64, f[2:4])
            ids = isempty(f[6]) ? [f[5]] : [f[5], f[6]]
            x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
            p = parameters(ids, parse(Float64, f[7]))
            expected = parse.(Float64, f[8:12])
            s = state(T, P, x, p)
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, expected[1]; rtol=6e-4, atol=0.02)
                @test isapprox(s.Z, expected[2]; rtol=0.0, atol=8e-5)
                @test isapprox(s.Ares_J_mol, expected[3]; rtol=8e-4, atol=0.08)
                @test isapprox(s.Hres_J_mol, expected[4]; rtol=8e-4, atol=0.5)
                @test isapprox(s.Sres_J_mol_K, expected[5]; rtol=1e-3, atol=0.003)
                q = pressure(T, s.rho_mol_m3, x, p)
                @test q.converged
                @test isapprox(q.P_Pa, P; rtol=2e-8)
                @test isapprox(q.Z, s.Z; rtol=1e-12)
            end
        end
    end
end

@testset "Limits and input validation" begin
    p = parameters(["CH4"])
    q = pressure(300.0, 0.0, [1.0], p)
    @test q.converged
    @test q.P_Pa == 0.0
    @test q.Z == 1.0
    @test q.Ares_J_mol == 0.0
    s = state(300.0, 0.01, [1.0], p)
    @test s.converged
    if s.converged
        @test isapprox(s.Z, 1.0; atol=1e-7)
        @test abs(s.Ares_J_mol) < 1e-4
        @test abs(s.lnphi[1]) < 1e-7
    end
    @test_throws ArgumentError state(0.0, 1e5, [1.0], p)
    @test_throws ArgumentError state(300.0, 0.0, [1.0], p)
    @test_throws ArgumentError state(300.0, 1e5, [0.5], p)
    @test_throws ArgumentError state(300.0, 1e5, [-1.0], p)
    @test_throws ArgumentError state(300.0, 1e5, [1.0], p, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], [1.0, 2.0], p.sigma, p.epsilon, p.kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 2.0], [3.7, 3.6],
        [150.0, 208.0], [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError pressure(300.0, -1.0, [1.0], p)
    @test_throws DomainError pressure(300.0, 1e9, [1.0], p)
end

@testset "Derivative consistency and fugacity" begin
    p = parameters(["N2", "CH4"], 0.03)
    T, P, x = 298.15, 8e6, [0.5, 0.5]
    s = state(T, P, x, p)
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        dt = 0.001
        dr = rho * 1e-5
        plusT = pressure(T + dt, rho, x, p)
        minusT = pressure(T - dt, rho, x, p)
        entropy_fd = -(plusT.Ares_J_mol - minusT.Ares_J_mol) / (2dt)
        @test isapprox(entropy_fd, s.Sres_J_mol_K; rtol=2e-6, atol=2e-6)
        plusR = pressure(T, rho + dr, x, p)
        minusR = pressure(T, rho - dr, x, p)
        derivativeA = (plusR.Ares_J_mol - minusR.Ares_J_mol) / (2dr)
        z_fd = 1.0 + rho * derivativeA / (PCSAFT.R * T)
        @test isapprox(z_fd, s.Z; rtol=2e-7, atol=2e-8)
        @test isapprox(s.Sres_P_J_mol_K,
                       s.Sres_J_mol_K + PCSAFT.R * log(s.Z); atol=1e-12)

        V = 1.0 / rho
        function extensive_helmholtz(amounts)
            total = sum(amounts)
            q = pressure(T, total / V, amounts / total, p)
            total * q.Ares_J_mol
        end
        dn = 1e-5
        for i in 1:2
            plus, minus = copy(x), copy(x)
            plus[i] += dn
            minus[i] -= dn
            chemical = (extensive_helmholtz(plus) -
                        extensive_helmholtz(minus)) / (2dn)
            lnphi_fd = chemical / (PCSAFT.R * T) - log(s.Z)
            @test isapprox(lnphi_fd, s.lnphi[i]; rtol=2e-6, atol=2e-7)
        end
        @test isapprox(sum(x .* s.lnphi),
                       s.Gres_J_mol / (PCSAFT.R * T); atol=1e-12)
    end
end

@testset "Component order and zero fractions" begin
    p = parameters(["N2", "CH4"], 0.03)
    reversep = parameters(["CH4", "N2"], 0.03)
    a = state(298.15, 8e6, [0.3, 0.7], p)
    b = state(298.15, 8e6, [0.7, 0.3], reversep)
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-9)
        @test isapprox(a.Hres_J_mol, b.Hres_J_mol; rtol=1e-9)
        @test isapprox(a.lnphi, reverse(b.lnphi); rtol=1e-8, atol=1e-10)
    end
    pure = parameters(["CH4"])
    a = state(298.15, 1e6, [0.0, 1.0], p)
    b = state(298.15, 1e6, [1.0], pure)
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-9)
        @test isapprox(a.Ares_J_mol, b.Ares_J_mol; rtol=1e-9)
        @test isapprox(a.lnphi[2], b.lnphi[1]; atol=1e-10)
    end
end

@testset "Bubble equilibrium balances" begin
    p = parameters(["propane", "n-hexane"])
    T, x = 350.0, [0.4, 0.6]
    b = bubble_point(T, x, p.m, p.sigma, p.epsilon, p.M, p.kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test all(v -> 0.0 < v < 1.0, b.y_vapor)
        l = state(T, b.P_Pa, x, p, "liquid")
        v = state(T, b.P_Pa, b.y_vapor, p, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-7)
            @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-7)
            for i in 1:2
                residual = log(x[i]) + l.lnphi[i] -
                           log(b.y_vapor[i]) - v.lnphi[i]
                @test abs(residual) < 3e-7
            end
        end
    end
    endpoint = bubble_point(T, [1.0, 0.0], p.m, p.sigma,
                            p.epsilon, p.M, p.kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        @test endpoint.equilibrium_residual < 1e-7
    end
end