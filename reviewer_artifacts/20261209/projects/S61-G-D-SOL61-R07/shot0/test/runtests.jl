using Test
using FrozenPCSAFT

const RGAS = FrozenPCSAFT.R
const AVOGADRO = FrozenPCSAFT.N_A

# These names and reference rows are used only in tests.
const FIXTURES = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

@testset "Frozen public states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        f = split(line, ','; keepempty=true)
        id = String(f[1])
        T = parse(Float64, f[2]) + 273.15
        P = parse(Float64, f[3]) * 1.0e5
        names = isempty(f[6]) ? [String(f[5])] : [String(f[5]), String(f[6])]
        params = [FIXTURES[name] for name in names]
        n = length(params)
        x1 = parse(Float64, f[4])
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        m = [p.m for p in params]
        sigma = [p.sigma for p in params]
        epsilon = [p.epsilon for p in params]
        mass = [p.mass for p in params]
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = kij[2, 1] = parse(Float64, f[7])
        end
        expected = parse.(Float64, f[8:12])

        @testset "$id" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, expected[1]; rtol=4.0e-4, atol=0.03)
                @test isapprox(s.Z, expected[2]; atol=1.0e-4, rtol=0.0)
                @test isapprox(s.Ares_J_mol, expected[3]; rtol=2.0e-4, atol=0.2)
                @test isapprox(s.Hres_J_mol, expected[4]; rtol=5.0e-4, atol=0.25)
                @test isapprox(s.Sres_J_mol_K, expected[5]; rtol=5.0e-3, atol=0.02)
                p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test p.converged
                @test isapprox(p.P_Pa, P; rtol=2.0e-9)
                @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol=1.0e-10, atol=1.0e-8)
                @test isapprox(s.Gres_J_mol,
                               s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
                               rtol=1.0e-11, atol=1.0e-8)
                @test isapprox(s.Gres_J_mol, RGAS * T * sum(x .* s.lnphi);
                               rtol=1.0e-11, atol=1.0e-8)
                @test isapprox(s.rho_mass_kg_m3,
                               s.rho_mol_m3 * sum(x .* mass) / 1000.0;
                               rtol=1.0e-12)
            end
        end
    end
end

@testset "Limits and independent thermodynamic checks" begin
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    kij = zeros(1, 1)
    vacuum = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1.0e-4, x, m, sigma, epsilon, kij)
    @test isapprox(dilute.Z, 1.0; atol=1.0e-7)
    @test isapprox(dilute.P_Pa, 1.0e-4 * RGAS * 300.0; rtol=1.0e-7)

    # Zero dispersion, m=1: independent Carnahan-Starling expressions.
    T = 400.0
    eta = 0.1
    d = 0.88 * 3.0
    b3 = Float64(pi) / 6.0 * d^3
    rho = eta / (b3 * AVOGADRO * 1.0e-30)
    hs = evaluate_pressure(T, rho, [1.0], [1.0], [3.0], [0.0], zeros(1, 1))
    zcs = (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3
    acs = (4.0 * eta - 3.0 * eta^2) / (1.0 - eta)^2
    @test isapprox(hs.Z, zcs; rtol=1.0e-12)
    @test isapprox(hs.Ares_J_mol / (RGAS * T), acs; rtol=1.0e-12)

    m2 = [1.0, 2.0020]
    s2 = [3.7039, 3.6184]
    e2 = [150.03, 208.11]
    mass2 = [16.0425, 44.0956]
    k2 = [0.0 0.02; 0.02 0.0]
    x2 = [0.37, 0.63]
    T2, P2 = 423.15, 8.0e6
    st = evaluate_state(T2, P2, x2, m2, s2, e2, mass2, k2, "stable")
    @test st.converged
    if st.converged
        rho2 = st.rho_mol_m3
        dt = 0.005
        ap = evaluate_pressure(T2 + dt, rho2, x2, m2, s2, e2, k2)
        am = evaluate_pressure(T2 - dt, rho2, x2, m2, s2, e2, k2)
        da_dT = (ap.Ares_J_mol / (RGAS * (T2 + dt)) -
                 am.Ares_J_mol / (RGAS * (T2 - dt))) / (2.0 * dt)
        hn = RGAS * T2 * (-T2 * da_dT + st.Z - 1.0)
        @test isapprox(hn, st.Hres_J_mol; rtol=2.0e-6, atol=1.0e-4)

        dr = rho2 * 1.0e-4
        rp = evaluate_pressure(T2, rho2 + dr, x2, m2, s2, e2, k2)
        rm = evaluate_pressure(T2, rho2 - dr, x2, m2, s2, e2, k2)
        zn = 1.0 + rho2 * (rp.Ares_J_mol - rm.Ares_J_mol) /
             (2.0 * dr * RGAS * T2)
        @test isapprox(zn, st.Z; rtol=2.0e-7, atol=1.0e-7)

        perm = [2, 1]
        swapped = evaluate_state(T2, P2, x2[perm], m2[perm], s2[perm],
                                 e2[perm], mass2[perm], k2[perm, perm], "stable")
        @test swapped.converged
        @test isapprox(swapped.rho_mol_m3, st.rho_mol_m3; rtol=1.0e-8)
        @test isapprox(swapped.lnphi[perm], st.lnphi; rtol=1.0e-8, atol=1.0e-9)
    end
end

@testset "Bubble fugacity and pressure closure" begin
    T = 300.0
    x = [0.5, 0.5]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    masses = [44.0956, 86.1754]
    kij = zeros(2, 2)
    b = bubble_point(T, x, m, sigma, epsilon, masses, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test all(v -> v > 0.0, b.y_vapor)
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, masses, kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon,
                           masses, kij, "vapor")
        @test l.converged && v.converged
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-6)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-6)
        @test maximum(abs.(log.(x) + l.lnphi -
                           log.(b.y_vapor) - v.lnphi)) < 1.0e-7
    end

    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, masses, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        l = evaluate_state(T, endpoint.P_Pa, [1.0, 0.0],
                           m, sigma, epsilon, masses, kij, "liquid")
        v = evaluate_state(T, endpoint.P_Pa, [1.0, 0.0],
                           m, sigma, epsilon, masses, kij, "vapor")
        @test abs(l.lnphi[1] - v.lnphi[1]) < 1.0e-7
    end
end

@testset "Invalid inputs and unsuccessful calculations" begin
    m, sigma, epsilon, masses = [1.0], [3.7039], [150.03], [16.0425]
    kij = zeros(1, 1)
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], [1.0, 2.0],
                                                sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0],
                                                m, sigma, epsilon, ones(1, 1))
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, sigma,
                                              epsilon, masses, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m, sigma,
                                              epsilon, masses, kij, "unknown")
    @test_throws DomainError evaluate_pressure(300.0, 1.0e12, [1.0],
                                               m, sigma, epsilon, kij)
    hot = bubble_point(1000.0, [1.0], m, sigma, epsilon, masses, kij)
    @test !hot.converged
end