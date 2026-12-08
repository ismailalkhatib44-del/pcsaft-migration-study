using Test
using TitanPCSAFT

# These named fixtures belong only to the test suite, never to the EOS.
const FIXTURES = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.2230, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.0300, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
)

@testset "Public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        fields = split(line, ','; keepempty=true)
        name = fields[1]
        T = parse(Float64, fields[2])
        P = parse(Float64, fields[3])
        x1 = parse(Float64, fields[4])
        names = isempty(fields[6]) ? [fields[5]] : [fields[5], fields[6]]
        data = [FIXTURES[n] for n in names]
        n = length(data)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        m = [v.m for v in data]
        sigma = [v.sigma for v in data]
        epsilon = [v.epsilon for v in data]
        mass = [v.mass for v in data]
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = kij[2, 1] = parse(Float64, fields[7])
        end
        expected = parse.(Float64, fields[8:12])
        @testset "$name" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test s.converged
            if s.converged
                # Public outputs are rounded; these are comparison tolerances,
                # independent of the tighter density-solver tolerance.
                @test isapprox(s.rho_mol_m3, expected[1]; rtol=5e-4, atol=0.02)
                @test isapprox(s.Z, expected[2]; rtol=2e-4, atol=6e-5)
                @test isapprox(s.Ares_J_mol, expected[3]; rtol=5e-4, atol=0.04)
                @test isapprox(s.Hres_J_mol, expected[4]; rtol=8e-4, atol=0.15)
                @test isapprox(s.Sres_J_mol_K, expected[5]; rtol=8e-4, atol=0.004)
                q = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test q.converged
                @test isapprox(q.P_Pa, P; rtol=3e-7)
            end
        end
    end
end

@testset "Thermodynamic derivatives and permutation" begin
    T = 310.0
    P = 4.0e6
    x = [0.31, 0.69]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        h = 1e-4
        Aminus = evaluate_pressure(T, rho * (1-h), x, m, sigma, epsilon, kij).Ares_J_mol
        Aplus = evaluate_pressure(T, rho * (1+h), x, m, sigma, epsilon, kij).Ares_J_mol
        @test isapprox(1 + (Aplus - Aminus) / (2h * R * T), s.Z; rtol=2e-7)

        dt = 1e-3
        Am = evaluate_pressure(T-dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
        Ap = evaluate_pressure(T+dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol
        @test isapprox(-(Ap-Am)/(2dt), s.Sres_J_mol_K; rtol=2e-7, atol=1e-8)
        @test isapprox(
            s.Hres_J_mol,
            s.Ares_J_mol + T*s.Sres_J_mol_K + R*T*(s.Z-1);
            rtol=1e-12,
        )
        @test isapprox(
            s.Gres_J_mol, s.Hres_J_mol - T*s.Sres_PT_J_mol_K;
            rtol=1e-12,
        )
        @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol/(R*T); atol=2e-12)

        # Differentiate total residual Helmholtz energy with respect to
        # component mole numbers at fixed T and V (initial total moles = 1).
        dn = 1e-5
        for k in 1:2
            np = copy(x)
            nm = copy(x)
            np[k] += dn
            nm[k] -= dn
            Np = sum(np)
            Nm = sum(nm)
            qp = evaluate_pressure(T, rho*Np, np./Np, m, sigma, epsilon, kij)
            qm = evaluate_pressure(T, rho*Nm, nm./Nm, m, sigma, epsilon, kij)
            mu = (Np*qp.Ares_J_mol - Nm*qm.Ares_J_mol)/(2dn*R*T)
            @test isapprox(mu, s.mu_res_RT[k]; rtol=2e-7, atol=2e-8)
        end

        reversed = evaluate_state(
            T, P, reverse(x), reverse(m), reverse(sigma), reverse(epsilon),
            reverse(mass), kij[[2,1], [2,1]], "stable",
        )
        @test reversed.converged
        @test isapprox(reversed.rho_mol_m3, rho; rtol=1e-11)
        @test isapprox(reversed.lnphi, reverse(s.lnphi); rtol=1e-10, atol=1e-12)
    end
end

@testset "Limits and invalid input" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    zero_density = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, zeros(1,1))
    @test zero_density.converged
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0

    dilute = evaluate_state(
        300.0, 1.0, [1.0], m, sigma, epsilon, [16.0425], zeros(1,1), "vapor",
    )
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-7)
    @test abs(dilute.lnphi[1]) < 1e-7

    # Hard-sphere limit: epsilon=0 and m=1 give Carnahan-Starling.
    rho = 5000.0
    hard = evaluate_pressure(300.0, rho, [1.0], [1.0], [3.0], [0.0], zeros(1,1))
    eta = hard.eta
    exact_Z = (1 + eta + eta^2 - eta^3)/(1-eta)^3
    @test isapprox(hard.Z, exact_Z; rtol=1e-13)

    @test_throws ArgumentError evaluate_pressure(
        0.0, 10.0, [1.0], m, sigma, epsilon, zeros(1,1),
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], m, sigma, epsilon, zeros(1,1),
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.9], m, sigma, epsilon, zeros(1,1),
    )
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 10.0, [1.0], [1.0, 2.0], sigma, epsilon, zeros(1,1),
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], m, sigma, epsilon, [16.0], zeros(1,1), "stable",
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.5,0.5], [1.0,1.0], [3.0,3.0], [100.0,100.0],
        [0.0 0.03; 0.02 0.0],
    )
end

@testset "Cryogenic phase roots and binary equilibrium" begin
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "vapor")
    stable = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "stable")
    @test liquid.converged && vapor.converged && stable.converged
    if liquid.converged && vapor.converged && stable.converged
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
        @test stable.Gres_J_mol <= min(liquid.Gres_J_mol, vapor.Gres_J_mol) + 1e-7
    end

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test all(y -> 0.0 < y < 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        L = evaluate_state(110.0, bubble.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        V = evaluate_state(
            110.0, bubble.P_Pa, bubble.y_vapor, m, sigma, epsilon, mass, kij, "vapor",
        )
        @test L.converged && V.converged
        if L.converged && V.converged
            residual = log.(x) .+ L.lnphi .- log.(bubble.y_vapor) .- V.lnphi
            @test maximum(abs.(residual)) < 1e-7
        end
    end

    endpoint = bubble_point(110.0, [0.0,1.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0,1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end