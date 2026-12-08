using Test
using PCSAFT

# Public fixtures are used exclusively for validation.
const PARAMETERS = Dict(
    "N2" => (28.0134, 1.2414, 3.2992, 89.223),
    "CH4" => (16.0425, 1.0, 3.7039, 150.030),
    "propane" => (44.0956, 2.0020, 3.6184, 208.110),
    "n-hexane" => (86.1754, 3.0576, 3.7983, 236.770)
)

d5(f, z, h) = (f(z - 2h) - 8f(z - h) + 8f(z + h) - f(z + 2h)) / (12h)

@testset "Public reference states" begin
    rows = readlines(joinpath(@__DIR__, "public_states.csv"))
    for line in rows[2:end]
        fields = split(line, ','; keepempty=true)
        @testset "$(fields[1])" begin
            T = parse(Float64, fields[2])
            P = parse(Float64, fields[3])
            x1 = parse(Float64, fields[4])
            names = isempty(fields[6]) ? [fields[5]] : [fields[5], fields[6]]
            parameters = [PARAMETERS[name] for name in names]
            masses = [p[1] for p in parameters]
            m = [p[2] for p in parameters]
            sigma = [p[3] for p in parameters]
            epsilon = [p[4] for p in parameters]
            n = length(names)
            x = n == 1 ? [1.0] : [x1, 1.0 - x1]
            kij = zeros(n, n)
            if n == 2
                kij[1, 2] = parse(Float64, fields[7])
                kij[2, 1] = kij[1, 2]
            end
            expected = parse.(Float64, fields[8:12])
            s = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, expected[1]; rtol=5e-4, atol=0.02)
                @test isapprox(s.Z, expected[2]; rtol=2e-4, atol=1e-4)
                @test isapprox(s.Ares_J_mol, expected[3]; rtol=2e-3, atol=0.05)
                @test isapprox(s.Hres_J_mol, expected[4]; rtol=3e-3, atol=0.2)
                @test isapprox(s.Sres_J_mol_K, expected[5]; rtol=3e-3, atol=0.005)
                @test all(isfinite, s.lnphi)
                q = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test q.converged
                @test isapprox(q.P_Pa, P; rtol=3e-8, atol=1e-4)
                @test isapprox(q.Ares_J_mol, s.Ares_J_mol; rtol=1e-12, atol=1e-8)
                @test isapprox(sum(x .* s.lnphi),
                               s.Ares_J_mol / (R * T) + s.Z - 1 - log(s.Z);
                               atol=2e-10)
            end
        end
    end
end

@testset "Parameterized EOS and thermodynamic identities" begin
    T = 380.0
    P = 2e6
    x = [0.3, 0.7]
    m = [1.3, 2.7]
    sigma = [3.1, 4.0]
    epsilon = [100.0, 240.0]
    masses = [25.0, 70.0]
    kij = [0.0 0.02; 0.02 0.0]
    s = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        arho(r) = evaluate_pressure(T, r, x, m, sigma, epsilon, kij).Ares_J_mol / (R*T)
        aT(t) = evaluate_pressure(t, rho, x, m, sigma, epsilon, kij).Ares_J_mol / (R*t)
        derivative_rho = d5(arho, rho, 1e-3*rho)
        derivative_T = d5(aT, T, 1e-3*T)
        @test isapprox(s.Z, 1 + rho*derivative_rho; rtol=2e-7, atol=2e-7)
        H = -R*T^2*derivative_T + R*T*(s.Z-1)
        @test isapprox(s.Hres_J_mol, H; rtol=2e-7, atol=2e-4)
        @test isapprox(s.Hres_J_mol,
                       s.Ares_J_mol + T*s.Sres_J_mol_K + R*T*(s.Z-1);
                       atol=2e-8)
        G = s.Ares_J_mol + R*T*(s.Z - 1 - log(s.Z))
        @test isapprox(G, s.Hres_J_mol - T*s.Sres_PT_J_mol_K; atol=2e-8)
        @test isapprox(s.Sres_PT_J_mol_K,
                       s.Sres_J_mol_K + R*log(s.Z); atol=1e-12)
        @test isapprox(s.rho_mass_kg_m3, rho*sum(x .* masses)/1000; rtol=1e-13)

        perm = [2, 1]
        sp = evaluate_state(T, P, x[perm], m[perm], sigma[perm],
                            epsilon[perm], masses[perm], kij[perm, perm], "stable")
        @test sp.converged
        if sp.converged
            @test isapprox(sp.rho_mol_m3, rho; rtol=2e-10)
            @test isapprox(sp.Hres_J_mol, s.Hres_J_mol; rtol=2e-10, atol=1e-7)
            @test isapprox(sp.lnphi[perm], s.lnphi; rtol=2e-10, atol=1e-10)
        end

        lambda = 1.17
        q = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
        scaled = evaluate_pressure(T, rho/lambda^3, x, m,
                                   sigma .* lambda, epsilon, kij)
        @test scaled.converged
        @test isapprox(scaled.Z, q.Z; rtol=2e-12, atol=2e-12)
        @test isapprox(scaled.Ares_J_mol, q.Ares_J_mol; rtol=2e-12, atol=2e-8)
        @test isapprox(scaled.P_Pa, q.P_Pa/lambda^3; rtol=2e-12)

        changed_mass = evaluate_state(T, P, x, m, sigma, epsilon,
                                      [50.0, 80.0], kij, "stable")
        @test changed_mass.converged
        @test changed_mass.rho_mol_m3 == rho
    end
end

@testset "Ideal gas and zero-composition limits" begin
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    kij = [0.0 0.03; 0.03 0.0]
    vacuum = evaluate_pressure(300.0, 0.0, [0.2, 0.8], m, sigma, epsilon, kij)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0
    s = evaluate_state(300.0, 1.0, [0.2, 0.8], m, sigma, epsilon,
                       [28.0134, 16.0425], kij, "stable")
    @test s.converged
    if s.converged
        @test isapprox(s.rho_mol_m3, 1/(R*300); rtol=1e-6)
        @test abs(s.Z-1) < 1e-6
        @test maximum(abs.(s.lnphi)) < 1e-6
        @test abs(s.Hres_J_mol) < 1e-3
    end
    mixed = evaluate_pressure(250.0, 500.0, [0.0, 1.0], m, sigma, epsilon, kij)
    pure = evaluate_pressure(250.0, 500.0, [1.0], [m[2]],
                             [sigma[2]], [epsilon[2]], zeros(1, 1))
    @test isapprox(mixed.Z, pure.Z; atol=2e-13)
    @test isapprox(mixed.Ares_J_mol, pure.Ares_J_mol; atol=1e-9)
end

@testset "Titan branches and bubble equilibrium" begin
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    L = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "liquid")
    V = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "vapor")
    @test L.converged
    @test V.converged
    if L.converged && V.converged
        @test L.rho_mol_m3 > V.rho_mol_m3
    end
    b = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test all(z -> 0 < z < 1, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 * 1.0001
        L = evaluate_state(110.0, b.P_Pa, x, m, sigma, epsilon, masses, kij, "liquid")
        V = evaluate_state(110.0, b.P_Pa, b.y_vapor, m, sigma, epsilon, masses, kij, "vapor")
        @test L.converged && V.converged
        if L.converged && V.converged
            @test isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3; rtol=3e-8)
            @test isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3; rtol=3e-8)
            residual = log.(x) .+ L.lnphi .- log.(b.y_vapor) .- V.lnphi
            @test maximum(abs.(residual)) < 2e-7
        end
    end
    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, masses, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end

@testset "Input rejection" begin
    x = [0.5, 0.5]
    m = [1.2, 1.0]
    sigma = [3.3, 3.7]
    epsilon = [90.0, 150.0]
    mass = [28.0, 16.0]
    kij = [0.0 0.03; 0.03 0.0]
    @test_throws ArgumentError evaluate_state(0.0, 1e5, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, sigma, epsilon, mass, kij, "gas")
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.2, 0.2], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.1, 1.1], m, sigma, epsilon, kij)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, x, [1.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, sigma, epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, sigma, epsilon, [0.1 0.0; 0.0 0.0])
    @test_throws ArgumentError bubble_point(110.0, [1.0], [1.0], [3.7], [150.0], [16.0], zeros(1, 1))
end