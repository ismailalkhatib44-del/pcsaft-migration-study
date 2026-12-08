using Test
using PCSAFT

# These supplied parameters and reference rows are used only by tests.
const COMPONENTS = (
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0000, 3.7039, 150.030, 16.0425),
    (2.0020, 3.6184, 208.110, 44.0956),
    (3.0576, 3.7983, 236.770, 86.1754)
)

function fixture(ids)
    ([COMPONENTS[i][1] for i in ids],
     [COMPONENTS[i][2] for i in ids],
     [COMPONENTS[i][3] for i in ids],
     [COMPONENTS[i][4] for i in ids])
end

@testset "Supplied public reference states" begin
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for row in rows[2:end]
        f = split(row, ',')
        T, P = parse(Float64, f[2]), parse(Float64, f[3])
        i, j = parse(Int, f[4]), parse(Int, f[5])
        x1, k = parse(Float64, f[6]), parse(Float64, f[7])
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        m, sigma, epsilon, mass = fixture(ids)
        kij = zeros(length(ids), length(ids))
        if j != 0
            kij[1, 2] = kij[2, 1] = k
        end
        expected = parse.(Float64, f[8:13])
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @testset "$(f[1])" begin
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, expected[1]; rtol=3e-4, atol=0.03)
                @test isapprox(s.mass_density_kg_m3, expected[2]; rtol=3e-4, atol=0.03)
                @test isapprox(s.Z, expected[3]; atol=2e-4)
                @test isapprox(s.Ares_J_mol, expected[4]; rtol=3e-3, atol=0.12)
                @test isapprox(s.Hres_J_mol, expected[5]; rtol=3e-3, atol=0.5)
                @test isapprox(s.Sres_J_mol_K, expected[6]; rtol=3e-3, atol=0.008)

                q = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test q.converged
                @test isapprox(q.P_Pa, P; rtol=3e-8, atol=1e-3)
                @test isapprox(q.Ares_J_mol, s.Ares_J_mol; rtol=1e-10, atol=1e-8)
                @test isapprox(P / (s.rho_mol_m3 * PCSAFT.R * T),
                               s.Z; rtol=3e-8)
                @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                               s.Gres_J_mol; rtol=1e-10, atol=1e-8)
                @test isapprox(sum(x .* s.lnphi),
                               s.Gres_J_mol / (PCSAFT.R * T);
                               rtol=1e-10, atol=1e-10)
            end
        end
    end
end

@testset "Helmholtz derivative consistency" begin
    m, sigma, epsilon, mass = fixture([2, 3])
    x = [0.4, 0.6]
    kij = [0.0 0.017; 0.017 0.0]
    T, rho = 350.0, 900.0
    p = PCSAFT._parameters(T, x, m, sigma, epsilon, kij; masses=mass)
    ctx = PCSAFT._context(p)
    eta = rho * PCSAFT.NUMBER_DENSITY_FACTOR * ctx.c[4]
    s = PCSAFT._properties(p, eta, ctx)
    @test s !== nothing
    if s !== nothing
        hr = rho * 1e-4
        qp = evaluate_pressure(T, rho + hr, x, m, sigma, epsilon, kij)
        qm = evaluate_pressure(T, rho - hr, x, m, sigma, epsilon, kij)
        arho = (qp.Ares_J_mol - qm.Ares_J_mol) / (2hr * PCSAFT.R * T)
        @test isapprox(1.0 + rho * arho, s.Z; rtol=2e-7, atol=2e-9)

        ht = 0.002
        ap = evaluate_pressure(T + ht, rho, x, m, sigma, epsilon, kij).Ares_J_mol /
             (PCSAFT.R * (T + ht))
        am = evaluate_pressure(T - ht, rho, x, m, sigma, epsilon, kij).Ares_J_mol /
             (PCSAFT.R * (T - ht))
        at = (ap - am) / (2ht)
        a = s.Ares_J_mol / (PCSAFT.R * T)
        @test isapprox(PCSAFT.R * T * (-T * at + s.Z - 1),
                       s.Hres_J_mol; rtol=2e-7, atol=1e-5)
        @test isapprox(PCSAFT.R * (-T * at - a),
                       s.Sres_J_mol_K; rtol=2e-7, atol=1e-7)
        @test isapprox(s.Sres_TP_J_mol_K - s.Sres_J_mol_K,
                       PCSAFT.R * log(s.Z); atol=1e-12)

        # Independent unconstrained-composition finite differences.
        ax = zeros(2)
        hx = 1e-5
        for i in 1:2
            xp, xm = copy(x), copy(x)
            xp[i] += hx
            xm[i] -= hx
            cp = PCSAFT._context(T, xp, m, sigma, epsilon, kij)
            cm = PCSAFT._context(T, xm, m, sigma, epsilon, kij)
            ep = rho * PCSAFT.NUMBER_DENSITY_FACTOR * cp.c[4]
            em = rho * PCSAFT.NUMBER_DENSITY_FACTOR * cm.c[4]
            ax[i] = (PCSAFT._a_eta(cp, ep) - PCSAFT._a_eta(cm, em)) / (2hx)
        end
        manual = [a + s.Z - 1 - log(s.Z) + ax[i] - sum(x .* ax) for i in 1:2]
        @test isapprox(manual, s.lnphi; rtol=2e-6, atol=1e-8)
    end
end

@testset "Limits and component ordering" begin
    m, sigma, epsilon, mass = fixture([1, 2])
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.25, 0.75]
    s = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")
    perm = [2, 1]
    r = evaluate_state(298.15, 8e6, x[perm], m[perm], sigma[perm],
                       epsilon[perm], mass[perm], kij[perm, perm], "stable")
    @test s.converged && r.converged
    if s.converged && r.converged
        @test isapprox(s.rho_mol_m3, r.rho_mol_m3; rtol=1e-10)
        @test isapprox(s.lnphi[perm], r.lnphi; atol=1e-10)
    end

    z = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
    dilute = evaluate_pressure(300.0, 1e-7, x, m, sigma, epsilon, kij)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-8)

    pure = evaluate_pressure(300.0, 1000.0, [1.0], m[1:1], sigma[1:1],
                             epsilon[1:1], zeros(1, 1))
    endpoint = evaluate_pressure(300.0, 1000.0, [1.0, 0.0],
                                 m, sigma, epsilon, kij)
    @test isapprox(pure.P_Pa, endpoint.P_Pa; rtol=1e-12)
    normalized = evaluate_pressure(300.0, 1000.0, [2.0, 6.0],
                                   m, sigma, epsilon, kij)
    normal = evaluate_pressure(300.0, 1000.0, x, m, sigma, epsilon, kij)
    @test normalized.P_Pa == normal.P_Pa
end

@testset "Saturation and binary bubble closure" begin
    m, sigma, epsilon, mass = fixture([2])
    T = 150.0
    b = bubble_point(T, [1.0], m, sigma, epsilon, mass, zeros(1, 1))
    @test b.converged
    if b.converged
        l = evaluate_state(T, b.P_Pa, [1.0], m, sigma, epsilon, mass,
                           zeros(1, 1), "liquid")
        v = evaluate_state(T, b.P_Pa, [1.0], m, sigma, epsilon, mass,
                           zeros(1, 1), "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            @test l.rho_mol_m3 > v.rho_mol_m3
            @test abs(l.lnphi[1] - v.lnphi[1]) < 1e-6
            @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
            @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
            st = evaluate_state(T, b.P_Pa, [1.0], m, sigma, epsilon, mass,
                                zeros(1, 1), "stable")
            @test st.converged
            @test st.Gres_J_mol <= min(l.Gres_J_mol, v.Gres_J_mol) + 1e-5
        end

        # Identical species may have equal phase compositions while
        # retaining physically distinct liquid and vapor densities.
        bi = bubble_point(T, [0.35, 0.65], repeat(m, 2), repeat(sigma, 2),
                          repeat(epsilon, 2), repeat(mass, 2), zeros(2, 2))
        @test bi.converged
        if bi.converged
            @test isapprox(bi.P_Pa, b.P_Pa; rtol=1e-6)
            @test isapprox(bi.y_vapor, [0.35, 0.65]; atol=1e-7)
        end
    end

    m, sigma, epsilon, mass = fixture([3, 4])
    x, kij, T = [0.4, 0.6], zeros(2, 2), 300.0
    b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test all(z -> 0.0 < z < 1.0, b.y_vapor)
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, kij, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            residual = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
            @test maximum(abs.(residual)) < 1e-6
            @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-7)
            @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-7)
        end
    end

    m, sigma, epsilon, mass = fixture([2])
    hot = bubble_point(1000.0, [1.0], m, sigma, epsilon, mass, zeros(1, 1))
    @test !hot.converged
end

@testset "Input validation" begin
    m, sigma, epsilon, mass = fixture([1, 2])
    x, kij = [0.5, 0.5], zeros(2, 2)
    @test_throws ArgumentError evaluate_state(0.0, 1e5, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1e9, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.0, 0.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.1, 1.1], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m[1:1], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, sigma, epsilon, [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, sigma, epsilon, [0.1 0.0; 0.0 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, [-1.0, 1.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, sigma, epsilon, [0.0, 1.0], kij, "stable")
end