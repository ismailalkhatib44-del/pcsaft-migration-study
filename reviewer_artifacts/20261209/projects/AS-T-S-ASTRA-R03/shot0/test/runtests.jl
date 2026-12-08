using Test
using TitanPCSAFT

const PARAMETERS = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
)

@testset "Supplied public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        row = split(line, ',')
        id = row[1]
        T, P = parse.(Float64, row[2:3])
        names = split(row[4], '+')
        components = [PARAMETERS[String(name)] for name in names]
        x1 = parse(Float64, row[5])
        x = length(names) == 1 ? [1.0] : [x1, 1 - x1]
        m = [c.m for c in components]
        sigma = [c.sigma for c in components]
        epsilon = [c.epsilon for c in components]
        mass = [c.mass for c in components]
        kij = zeros(length(x), length(x))
        if row[4] == "N2+CH4"
            kij[1, 2] = kij[2, 1] = 0.03
        end
        expected = parse.(Float64, row[6:10])
        @testset "$id" begin
            state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test state.converged
            if state.converged
                # Public values are rounded, and derive from an independently
                # captured implementation rather than exact analytic fixtures.
                @test isapprox(state.rho_mol_m3, expected[1]; rtol=5e-4, atol=0.02)
                @test isapprox(state.Z, expected[2]; rtol=2e-4, atol=6e-5)
                @test isapprox(state.Ares_J_mol, expected[3]; rtol=1e-3, atol=0.15)
                @test isapprox(state.Hres_J_mol, expected[4]; rtol=2e-3, atol=0.5)
                @test isapprox(state.Sres_J_mol_K, expected[5]; rtol=3e-3, atol=0.01)
                pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test pressure.converged
                @test isapprox(pressure.P_Pa, P; rtol=1e-8, atol=3e-6)
            end
        end
    end
end

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

@testset "Thermodynamic consistency and zero-density limit" begin
    x = [0.37, 0.63]
    T = 300.0
    rho = 1200.0
    pressure = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    state = evaluate_state(T, pressure.P_Pa, x, m, sigma, epsilon, mass, kij, "stable")
    @test pressure.converged
    @test state.converged
    @test isapprox(state.rho_mol_m3, rho; rtol=1e-8)

    hr = 0.01
    ap = evaluate_pressure(T, rho + hr, x, m, sigma, epsilon, kij).Ares_J_mol / (R*T)
    am = evaluate_pressure(T, rho - hr, x, m, sigma, epsilon, kij).Ares_J_mol / (R*T)
    @test isapprox(rho * (ap - am) / (2*hr), pressure.Z - 1;
                   rtol=2e-7, atol=2e-8)

    ht = 0.002
    aplus = evaluate_pressure(T + ht, rho, x, m, sigma, epsilon, kij).Ares_J_mol /
            (R*(T + ht))
    aminus = evaluate_pressure(T - ht, rho, x, m, sigma, epsilon, kij).Ares_J_mol /
             (R*(T - ht))
    expected_h = R*T*(-T*(aplus - aminus)/(2*ht) + pressure.Z - 1)
    @test isapprox(state.Hres_J_mol, expected_h; rtol=2e-7, atol=1e-5)
    @test isapprox(state.Hres_J_mol,
                   state.Ares_J_mol + T*state.Sres_J_mol_K + R*T*(state.Z - 1);
                   rtol=1e-12, atol=1e-9)
    @test isapprox(state.Sres_PT_J_mol_K,
                   state.Sres_J_mol_K + R*log(state.Z); atol=1e-12)

    # Differentiate total residual Helmholtz energy with respect to mole
    # numbers at constant volume; both density and composition must change.
    volume = 1 / rho
    function total_reduced_helmholtz(n)
        ntotal = sum(n)
        result = evaluate_pressure(T, ntotal / volume, n ./ ntotal,
                                   m, sigma, epsilon, kij)
        return ntotal * result.Ares_J_mol / (R*T)
    end
    for i in 1:2
        np, nm = copy(x), copy(x)
        hn = 1e-5
        np[i] += hn
        nm[i] -= hn
        mu = (total_reduced_helmholtz(np) - total_reduced_helmholtz(nm)) / (2*hn)
        @test isapprox(mu, state.lnphi[i] + log(state.Z); rtol=2e-7, atol=1e-8)
    end

    zero_state = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    # Changing component order must only permute component outputs.
    permutation = [2, 1]
    permuted = evaluate_state(T, pressure.P_Pa, x[permutation], m[permutation],
                             sigma[permutation], epsilon[permutation],
                             mass[permutation], kij[permutation, permutation], "stable")
    @test permuted.converged
    @test isapprox(permuted.rho_mol_m3, state.rho_mol_m3; rtol=1e-9)
    @test all(isapprox.(permuted.lnphi, state.lnphi[permutation]; atol=1e-9))
end

@testset "Cryogenic branches and bubble equilibrium" begin
    x = [0.2, 0.8]
    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "vapor")
    @test liquid.converged
    @test vapor.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=2e-15)
        @test all(v -> 0 < v < 1, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(110.0, bubble.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                           m, sigma, epsilon, mass, kij, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(bubble.y_vapor) .- v.lnphi)) < 2e-6
        pl = evaluate_pressure(110.0, bubble.rho_liquid_mol_m3,
                              x, m, sigma, epsilon, kij)
        pv = evaluate_pressure(110.0, bubble.rho_vapor_mol_m3,
                              bubble.y_vapor, m, sigma, epsilon, kij)
        @test isapprox(pl.P_Pa, bubble.P_Pa; rtol=1e-8, atol=3e-6)
        @test isapprox(pv.P_Pa, bubble.P_Pa; rtol=1e-8, atol=3e-6)
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end

@testset "Input rejection" begin
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, [0.2, 0.8],
                                                 m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [0.2, 0.8],
                                                 m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.2, 0.7],
                                                 m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [-0.2, 1.2],
                                                 m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.2, 0.8],
                                                 [1.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.2, 0.8],
                                                 m, sigma, epsilon,
                                                 [0.0 0.03; 0.02 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [0.2, 0.8],
                                               m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.2, 0.8],
                                               m, sigma, epsilon, mass, kij, "unknown")
end