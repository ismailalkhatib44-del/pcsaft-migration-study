using Test
using TitanPCSAFT

# These names and public case identifiers occur only in validation material.
const COMPONENTS = Dict(
    "N2" => (M=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    "CH4" => (M=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    "propane" => (M=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    "n-hexane" => (M=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
)

@testset "Frozen public references" begin
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))
    @test length(rows) == 21
    for row in rows[2:end]
        fields = split(row, ','; keepempty=true)
        id = fields[1]
        T, P, x1 = parse.(Float64, fields[2:4])
        names = isempty(fields[6]) ? [fields[5]] : [fields[5], fields[6]]
        components = [COMPONENTS[String(name)] for name in names]
        n = length(components)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        m = [c.m for c in components]
        sigma = [c.sigma for c in components]
        epsilon = [c.epsilon for c in components]
        masses = [c.M for c in components]
        K = zeros(n, n)
        if n == 2
            K[1, 2] = parse(Float64, fields[7])
            K[2, 1] = K[1, 2]
        end
        expected = parse.(Float64, fields[8:13])

        @testset "$id" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, masses, K, "stable")
            @test s.converged
            @test all(isfinite, s.lnphi)
            @test length(s.lnphi) == n
            # References have rounded displays and independent numerical constants.
            @test isapprox(s.rho_mol_m3, expected[1]; rtol=2e-4, atol=0.02)
            @test isapprox(s.Z, expected[2]; rtol=2e-4, atol=6e-5)
            @test isapprox(s.Ares_J_mol, expected[3]; rtol=3e-4, atol=0.03)
            @test isapprox(s.Hres_J_mol, expected[4]; rtol=3e-4, atol=0.03)
            @test isapprox(s.Sres_J_mol_K, expected[5]; rtol=5e-4, atol=0.002)
            @test isapprox(s.rho_mass_kg_m3, expected[6]; rtol=2e-4, atol=0.01)
            q = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, K)
            @test q.converged
            @test isapprox(q.P_Pa, P; rtol=4e-8)
            @test isapprox(q.Ares_J_mol, s.Ares_J_mol; rtol=1e-11, atol=1e-9)
        end
    end
end

const X = [0.35, 0.65]
const MSEG = [1.2414, 1.0]
const SIGMA = [3.2992, 3.7039]
const EPSILON = [89.223, 150.030]
const MASSES = [28.0134, 16.0425]
const KPAIR = [0.0 0.03; 0.03 0.0]

@testset "Thermodynamic identities" begin
    T, P = 298.15, 2.0e6
    s = evaluate_state(T, P, X, MSEG, SIGMA, EPSILON, MASSES, KPAIR, "stable")
    rho = s.rho_mol_m3
    dr = rho * 1.0e-5
    am = evaluate_pressure(T, rho - dr, X, MSEG, SIGMA, EPSILON, KPAIR).Ares_J_mol
    ap = evaluate_pressure(T, rho + dr, X, MSEG, SIGMA, EPSILON, KPAIR).Ares_J_mol
    zfd = 1.0 + rho * (ap - am) / (2.0 * dr * R * T)
    @test isapprox(s.Z, zfd; rtol=1e-7, atol=1e-8)

    dt = T * 1.0e-5
    amT = evaluate_pressure(T - dt, rho, X, MSEG, SIGMA, EPSILON, KPAIR).Ares_J_mol
    apT = evaluate_pressure(T + dt, rho, X, MSEG, SIGMA, EPSILON, KPAIR).Ares_J_mol
    aT = (apT / (R * (T + dt)) - amT / (R * (T - dt))) / (2.0 * dt)
    hfd = R * T * (-T * aT + s.Z - 1.0)
    @test isapprox(s.Hres_J_mol, hfd; rtol=2e-7, atol=2e-5)

    @test isapprox(s.Hres_J_mol - s.Ares_J_mol,
                   T * s.Sres_J_mol_K + R * T * (s.Z - 1.0);
                   rtol=1e-12, atol=1e-10)
    @test isapprox(s.Sres_TP_J_mol_K,
                   s.Sres_J_mol_K + R * log(s.Z);
                   rtol=1e-12, atol=1e-12)
    @test isapprox(sum(X .* s.lnphi), s.Gres_J_mol / (R * T);
                   rtol=1e-11, atol=1e-12)

    # Differentiate total residual Helmholtz energy with respect to amounts
    # at fixed volume and temperature, independently of the composition AD.
    dn = 1.0e-6
    for k in 1:2
        np, nm = copy(X), copy(X)
        np[k] += dn
        nm[k] -= dn
        Np, Nm = sum(np), sum(nm)
        Ap = Np * evaluate_pressure(T, rho * Np, np ./ Np,
                                    MSEG, SIGMA, EPSILON, KPAIR).Ares_J_mol
        Am = Nm * evaluate_pressure(T, rho * Nm, nm ./ Nm,
                                    MSEG, SIGMA, EPSILON, KPAIR).Ares_J_mol
        mu_fd = (Ap - Am) / (2.0 * dn * R * T)
        @test isapprox(mu_fd, s.lnphi[k] + log(s.Z);
                       rtol=2e-6, atol=2e-8)
    end
end

@testset "Limits, permutation, and explicit parameters" begin
    z = evaluate_pressure(300.0, 0.0, X, MSEG, SIGMA, EPSILON, KPAIR)
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0

    d = evaluate_pressure(300.0, 1.0e-6, X, MSEG, SIGMA, EPSILON, KPAIR)
    @test abs(d.Z - 1.0) < 1.0e-8
    @test abs(d.Ares_J_mol) < 1.0e-4

    s = evaluate_state(298.15, 8e6, X, MSEG, SIGMA, EPSILON, MASSES, KPAIR, "stable")
    order = [2, 1]
    q = evaluate_state(298.15, 8e6, X[order], MSEG[order], SIGMA[order],
                       EPSILON[order], MASSES[order], KPAIR[order, order], "stable")
    @test isapprox(s.rho_mol_m3, q.rho_mol_m3; rtol=1e-10)
    @test isapprox(s.Hres_J_mol, q.Hres_J_mol; rtol=1e-10)
    @test all(isapprox.(s.lnphi[order], q.lnphi; rtol=1e-9, atol=1e-10))

    a = evaluate_pressure(300.0, 1000.0, [1.0], [0.9285], [3.4784],
                          [122.23], zeros(1, 1))
    @test a.converged
    @test isfinite(a.P_Pa)

    a1 = evaluate_pressure(300.0, 1000.0, [1.0], [MSEG[1]], [SIGMA[1]],
                           [EPSILON[1]], zeros(1, 1))
    a2 = evaluate_pressure(300.0, 1000.0, [1.0, 0.0],
                           MSEG, SIGMA, EPSILON, KPAIR)
    @test isapprox(a1.P_Pa, a2.P_Pa; rtol=1e-12)
    @test isapprox(a1.Ares_J_mol, a2.Ares_J_mol; rtol=1e-12)
end

@testset "Phase roots and bubble equilibrium" begin
    x = [0.2, 0.8]
    T, P = 90.0, 1.5e5
    l = evaluate_state(T, P, x, MSEG, SIGMA, EPSILON, MASSES, KPAIR, "liquid")
    v = evaluate_state(T, P, x, MSEG, SIGMA, EPSILON, MASSES, KPAIR, "vapor")
    @test l.rho_mol_m3 > v.rho_mol_m3
    stable = evaluate_state(T, P, x, MSEG, SIGMA, EPSILON, MASSES, KPAIR, "stable")
    @test stable.Gres_J_mol <= min(l.Gres_J_mol, v.Gres_J_mol) + 1e-5

    b = bubble_point(110.0, x, MSEG, SIGMA, EPSILON, MASSES, KPAIR)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=2e-15)
        @test all(t -> 0.0 <= t <= 1.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.0, b.P_Pa, x, MSEG, SIGMA, EPSILON,
                           MASSES, KPAIR, "liquid")
        v = evaluate_state(110.0, b.P_Pa, b.y_vapor, MSEG, SIGMA, EPSILON,
                           MASSES, KPAIR, "vapor")
        residual = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
        @test maximum(abs, residual) < 2e-7
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-7)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-7)
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], MSEG, SIGMA, EPSILON, MASSES, KPAIR)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end

@testset "Input rejection" begin
    @test_throws DomainError evaluate_pressure(0.0, 1.0, X, MSEG, SIGMA, EPSILON, KPAIR)
    @test_throws DomainError evaluate_pressure(300.0, -1.0, X, MSEG, SIGMA, EPSILON, KPAIR)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.1, 0.1],
                                                  MSEG, SIGMA, EPSILON, KPAIR)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.1, 1.1],
                                                  MSEG, SIGMA, EPSILON, KPAIR)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, X, [1.0],
                                                  SIGMA, EPSILON, KPAIR)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, X, MSEG, SIGMA,
                                                  EPSILON, [0.0 0.1; 0.0 0.0])
    @test_throws DomainError evaluate_state(300.0, 0.0, X, MSEG, SIGMA,
                                            EPSILON, MASSES, KPAIR, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, X, MSEG, SIGMA,
                                               EPSILON, MASSES, KPAIR, "solid")
    @test_throws ArgumentError evaluate_pressure(NaN, 1.0, X, MSEG, SIGMA,
                                                  EPSILON, KPAIR)
end