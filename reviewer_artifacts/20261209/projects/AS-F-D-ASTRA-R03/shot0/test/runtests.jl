using Test
using PCSAFT

const RGAS = 8.31446261815324

# These fixture names exist only in tests. The implementation accepts parameters.
const PARAMETERS = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
)

function parameter_vectors(names)
    ps = [PARAMETERS[name] for name in names]
    return (
        [p.m for p in ps],
        [p.sigma for p in ps],
        [p.epsilon for p in ps],
        [p.mass for p in ps],
    )
end

@testset "Public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        isempty(strip(line)) && continue
        f = split(line, ','; keepempty=true)
        id = String(f[1])
        T = parse(Float64, f[2])
        P = parse(Float64, f[3])
        x1 = parse(Float64, f[4])
        names = isempty(f[6]) ? [String(f[5])] : [String(f[5]), String(f[6])]
        m, sigma, epsilon, mass = parameter_vectors(names)
        n = length(names)
        x = n == 1 ? [1.0] : [x1, 1 - x1]
        k = parse(Float64, f[7])
        kij = n == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
        ref = parse.(Float64, f[8:12])
        @testset "$id" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, ref[1]; rtol=5e-4, atol=0.02)
                @test isapprox(s.Z, ref[2]; rtol=5e-4, atol=5e-5)
                @test isapprox(s.Ares_J_mol, ref[3]; rtol=2e-3, atol=0.03)
                @test isapprox(s.Hres_J_mol, ref[4]; rtol=2e-3, atol=0.1)
                @test isapprox(s.Sres_J_mol_K, ref[5]; rtol=3e-3, atol=0.003)

                p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test p.converged
                @test isapprox(p.P_Pa, P; rtol=1e-8, atol=1e-4)
                @test isapprox(s.Z, P / (s.rho_mol_m3 * RGAS * T); rtol=1e-8)
                @test isapprox(
                    s.Sres_TP_J_mol_K,
                    s.Sres_J_mol_K + RGAS * log(s.Z);
                    atol=1e-11,
                )
                gres = s.Ares_J_mol / (RGAS * T) + s.Z - 1 - log(s.Z)
                @test isapprox(sum(x .* s.lnphi), gres; atol=2e-10)
            end
        end
    end
end

@testset "Domain checks and dilute limit" begin
    x = [1.0]
    m, sigma, epsilon, mass = parameter_vectors(["CH4"])
    kij = zeros(1, 1)
    z = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test z.converged
    @test z.P_Pa == 0
    @test z.Z == 1
    @test z.Ares_J_mol == 0

    d = evaluate_pressure(300.0, 1e-8, x, m, sigma, epsilon, kij)
    @test d.converged
    @test isapprox(d.Z, 1.0; atol=1e-10)
    @test abs(d.Ares_J_mol) < 1e-6

    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, [0.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, sigma, epsilon, ones(1, 1))
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, x, m, sigma, epsilon, mass, kij, "stable",
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, x, m, sigma, epsilon, mass, kij, "unknown",
    )
    @test !evaluate_pressure(300.0, 1e9, x, m, sigma, epsilon, kij).converged

    m2, s2, e2, _ = parameter_vectors(["CH4", "propane"])
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], m2, s2, e2, [0.0 0.1; 0.2 0.0],
    )
end

@testset "Thermodynamic derivatives and component order" begin
    T = 450.0
    rho = 1500.0
    x = [0.4, 0.6]
    m, sigma, epsilon, mass = parameter_vectors(["CH4", "propane"])
    kij = [0.0 0.017; 0.017 0.0]

    p = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    @test p.converged
    @test p.P_Pa > 0
    s = evaluate_state(T, p.P_Pa, x, m, sigma, epsilon, mass, kij, "vapor")
    @test s.converged
    if s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=1e-8)
        h = 1e-5
        ap = evaluate_pressure(T, rho * (1 + h), x, m, sigma, epsilon, kij)
        am = evaluate_pressure(T, rho * (1 - h), x, m, sigma, epsilon, kij)
        zd = (ap.Ares_J_mol - am.Ares_J_mol) / (2 * h * RGAS * T)
        @test isapprox(zd, s.Z - 1; rtol=2e-7, atol=2e-9)

        dt = T * 1e-5
        tp = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, kij)
        tm = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, kij)
        aT = (tp.Ares_J_mol / (RGAS * (T + dt)) -
              tm.Ares_J_mol / (RGAS * (T - dt))) / (2 * dt)
        href = -RGAS * T^2 * aT + RGAS * T * (s.Z - 1)
        @test isapprox(href, s.Hres_J_mol; rtol=2e-7, atol=1e-5)

        perm = [2, 1]
        reverse_state = evaluate_state(
            T, p.P_Pa, x[perm], m[perm], sigma[perm], epsilon[perm],
            mass[perm], kij[perm, perm], "vapor",
        )
        @test reverse_state.converged
        if reverse_state.converged
            @test isapprox(reverse_state.rho_mol_m3, s.rho_mol_m3; rtol=1e-10)
            @test isapprox(reverse_state.Ares_J_mol, s.Ares_J_mol; rtol=1e-10)
            @test isapprox(reverse_state.lnphi[perm], s.lnphi; rtol=1e-9, atol=1e-10)
        end
    end
end

function check_bubble(T, x, m, sigma, epsilon, mass, kij)
    b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0
        @test isapprox(sum(b.y_vapor), 1.0; atol=2e-15)
        @test all(v -> v >= 0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(
            T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, kij, "vapor",
        )
        @test l.converged && v.converged
        if l.converged && v.converged
            @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-7)
            @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-7)
            for i in eachindex(x)
                if x[i] > 0
                    residual = log(x[i]) + l.lnphi[i] -
                               log(b.y_vapor[i]) - v.lnphi[i]
                    @test abs(residual) < 1e-6
                end
            end
        end
    end
    return b
end

@testset "Coexistence and endpoint handling" begin
    m, sigma, epsilon, mass = parameter_vectors(["CH4"])
    check_bubble(150.0, [1.0], m, sigma, epsilon, mass, zeros(1, 1))

    # Identical components reduce to pure-fluid saturation at any composition.
    check_bubble(
        150.0, [0.3, 0.7], [m[1], m[1]], [sigma[1], sigma[1]],
        [epsilon[1], epsilon[1]], [mass[1], mass[1]], zeros(2, 2),
    )

    m2, s2, e2, mw2 = parameter_vectors(["CH4", "propane"])
    check_bubble(150.0, [1.0, 0.0], m2, s2, e2, mw2, zeros(2, 2))

    mh, sh, eh, mwh = parameter_vectors(["propane", "n-hexane"])
    check_bubble(320.0, [0.4, 0.6], mh, sh, eh, mwh, zeros(2, 2))

    # An identical-component fluid well above its critical temperature has
    # no distinct vapor-liquid saturation solution.
    b = bubble_point(
        500.0, [0.5, 0.5], [m[1], m[1]], [sigma[1], sigma[1]],
        [epsilon[1], epsilon[1]], [mass[1], mass[1]], zeros(2, 2),
    )
    @test !b.converged
end