using Test
using PCSAFT

const RGAS = 8.31446261815324
const NAV = 6.02214076e23

# Public fixtures are used only by tests. Production functions receive
# explicit numerical parameters and never inspect component names or case IDs.
const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(ids, interaction=0.0)
    n = length(ids)
    m = [COMPONENTS[i].m for i in ids]
    sigma = [COMPONENTS[i].sigma for i in ids]
    epsilon = [COMPONENTS[i].epsilon for i in ids]
    mass = [COMPONENTS[i].mass for i in ids]
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = interaction
        kij[2, 1] = interaction
    end
    return (m=m, sigma=sigma, epsilon=epsilon, mass=mass, kij=kij)
end

function state(T, P, x, p, phase="stable")
    return evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.mass, p.kij, phase)
end

function pressure(T, rho, x, p)
    return evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, p.kij)
end

function bubble(T, x, p)
    return bubble_point(T, x, p.m, p.sigma, p.epsilon, p.mass, p.kij)
end

@testset "Input validation and limiting cases" begin
    p = parameters([1, 2], 0.03)
    @test_throws ArgumentError state(0.0, 1.0e6, [0.5, 0.5], p)
    @test_throws ArgumentError state(300.0, -1.0, [0.5, 0.5], p)
    @test_throws ArgumentError state(NaN, 1.0e6, [0.5, 0.5], p)
    @test_throws ArgumentError state(300.0, 1.0e6, [0.4, 0.4], p)
    @test_throws ArgumentError state(300.0, 1.0e6, [-0.1, 1.1], p)
    @test_throws ArgumentError state(300.0, 1.0e6, [1.0], p)
    @test_throws ArgumentError state(300.0, 1.0e6, [0.5, 0.5], p, "unknown")
    @test_throws ArgumentError pressure(300.0, -1.0, [0.5, 0.5], p)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, [0.5, 0.5], p.m, p.sigma, p.epsilon, [0.0 0.03; 0.02 0.0]
    )

    zero_state = pressure(300.0, 0.0, [0.5, 0.5], p)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = pressure(300.0, 1.0e-7, [0.5, 0.5], p)
    @test dilute.converged
    @test abs(dilute.Z - 1.0) < 1.0e-9
    @test abs(dilute.Ares_J_mol) < 1.0e-6

    pure = parameters([1])
    endpoint = pressure(300.0, 1500.0, [1.0, 0.0], p)
    single = pressure(300.0, 1500.0, [1.0], pure)
    @test isapprox(endpoint.P_Pa, single.P_Pa; rtol=1.0e-12)
    @test isapprox(endpoint.Ares_J_mol, single.Ares_J_mol; rtol=1.0e-12)

    # An independent analytic check: the m=1, epsilon=0 hard-sphere limit.
    eta = 0.12
    sigma = 3.7
    diameter = 0.88 * sigma
    rho = eta / ((pi / 6.0) * NAV * 1.0e-30 * diameter^3)
    hs = evaluate_pressure(300.0, rho, [1.0], [1.0], [sigma], [0.0], zeros(1, 1))
    zcs = (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3
    acs = (4.0 * eta - 3.0 * eta^2) / (1.0 - eta)^2
    @test hs.converged
    @test isapprox(hs.Z, zcs; rtol=2.0e-13)
    @test isapprox(hs.Ares_J_mol / (RGAS * 300.0), acs; rtol=2.0e-13)
end

@testset "Twenty supplied public reference states" begin
    cases = NamedTuple[]
    temperatures = [298.15, 298.15, 423.15, 548.15]
    for component in 1:4
        for P in (1.0e6, 1.0e7)
            push!(cases, (
                T=temperatures[component], P=P, x=[1.0],
                p=parameters([component])
            ))
        end
    end
    for (ids, T, k) in (([1, 2], 298.15, 0.03),
                       ([2, 3], 423.15, 0.0),
                       ([3, 4], 548.15, 0.0))
        for (P, x1) in ((2.0e6, 0.5), (8.0e6, 0.25),
                        (8.0e6, 0.5), (8.0e6, 0.75))
            push!(cases, (T=T, P=P, x=[x1, 1.0 - x1], p=parameters(ids, k)))
        end
    end

    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    reference = [
        parse.(Float64, split(line, ',')[2:end])
        for line in lines[2:end] if !isempty(strip(line))
    ]
    @test length(reference) == length(cases) == 20

    for i in eachindex(cases)
        c = cases[i]
        expected = reference[i]
        result = state(c.T, c.P, c.x, c.p)
        @testset "PUB-$(lpad(string(i), 2, '0'))" begin
            @test result.converged
            if result.converged
                # The reference is rounded display data, not full-precision output.
                @test isapprox(result.rho_mol_m3, expected[1]; rtol=3.0e-4, atol=0.03)
                @test isapprox(result.rho_mass_kg_m3, expected[2]; rtol=3.0e-4, atol=0.015)
                @test isapprox(result.Z, expected[3]; rtol=2.0e-4, atol=7.0e-5)
                @test isapprox(result.Ares_J_mol, expected[4]; rtol=3.0e-4, atol=0.02)
                @test isapprox(result.Hres_J_mol, expected[5]; rtol=3.0e-4, atol=0.05)
                @test isapprox(result.Sres_J_mol_K, expected[6]; rtol=2.0e-3, atol=0.002)

                back = pressure(c.T, result.rho_mol_m3, c.x, c.p)
                @test back.converged
                @test isapprox(back.P_Pa, c.P; rtol=5.0e-9)
                @test isapprox(
                    sum(c.x .* result.lnphi),
                    result.Gres_TP_J_mol / (RGAS * c.T);
                    atol=2.0e-12, rtol=2.0e-12
                )
            end
        end
    end
end

@testset "Independent derivative and thermodynamic checks" begin
    p = parameters([1, 2], 0.03)
    T = 298.15
    P = 8.0e6
    x = [0.4, 0.6]
    s = state(T, P, x, p)
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        alpha_at_density(r) = pressure(T, r, x, p).Ares_J_mol / (RGAS * T)
        dr = rho * 1.0e-4
        da_dr = (alpha_at_density(rho + dr) - alpha_at_density(rho - dr)) / (2.0 * dr)
        @test isapprox(s.Z, 1.0 + rho * da_dr; rtol=3.0e-7, atol=1.0e-8)

        alpha_at_temperature(t) = pressure(t, rho, x, p).Ares_J_mol / (RGAS * t)
        dt = T * 1.0e-4
        da_dt = (alpha_at_temperature(T + dt) - alpha_at_temperature(T - dt)) / (2.0 * dt)
        h_fd = RGAS * T * (-T * da_dt + s.Z - 1.0)
        @test isapprox(s.Hres_J_mol, h_fd; rtol=3.0e-6, atol=2.0e-4)
        @test isapprox(
            s.Sres_TP_J_mol_K,
            s.Sres_J_mol_K + RGAS * log(s.Z);
            atol=2.0e-12
        )
        @test isapprox(
            s.Gres_TP_J_mol,
            s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
            atol=2.0e-9
        )

        # Differentiate total residual Helmholtz energy with respect to
        # component amounts at fixed volume; this checks composition projection.
        dn = 1.0e-5
        for component in 1:2
            plus = copy(x)
            minus = copy(x)
            plus[component] += dn
            minus[component] -= dn
            nplus = sum(plus)
            nminus = sum(minus)
            ap = pressure(T, rho * nplus, plus ./ nplus, p).Ares_J_mol / (RGAS * T)
            am = pressure(T, rho * nminus, minus ./ nminus, p).Ares_J_mol / (RGAS * T)
            chemical = (nplus * ap - nminus * am) / (2.0 * dn)
            @test isapprox(chemical, s.lnphi[component] + log(s.Z); atol=2.0e-6, rtol=2.0e-6)
        end

        perm = [2, 1]
        reversed = evaluate_state(
            T, P, x[perm], p.m[perm], p.sigma[perm], p.epsilon[perm],
            p.mass[perm], p.kij[perm, perm], "stable"
        )
        @test reversed.converged
        if reversed.converged
            @test isapprox(reversed.rho_mol_m3, rho; rtol=2.0e-9)
            @test isapprox(reversed.lnphi, s.lnphi[perm]; rtol=2.0e-9, atol=2.0e-10)
            @test isapprox(reversed.Hres_J_mol, s.Hres_J_mol; rtol=2.0e-9)
        end
    end
end

@testset "Coexistence calculations" begin
    pure = parameters([3])
    saturation = bubble(300.0, [1.0], pure)
    @test saturation.converged
    if saturation.converged
        @test saturation.rho_liquid_mol_m3 > saturation.rho_vapor_mol_m3
        l = state(300.0, saturation.P_Pa, [1.0], pure, "liquid")
        v = state(300.0, saturation.P_Pa, [1.0], pure, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            @test abs(l.lnphi[1] - v.lnphi[1]) < 2.0e-7
        end
    end

    binary = parameters([3, 4])
    T = 330.0
    x = [0.5, 0.5]
    b = bubble(T, x, binary)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=2.0e-14)
        @test all(z -> 0.0 < z < 1.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = state(T, b.P_Pa, x, binary, "liquid")
        v = state(T, b.P_Pa, b.y_vapor, binary, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            residual = log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi
            @test maximum(abs.(residual)) < 2.0e-7
            pl = pressure(T, b.rho_liquid_mol_m3, x, binary)
            pv = pressure(T, b.rho_vapor_mol_m3, b.y_vapor, binary)
            @test isapprox(pl.P_Pa, b.P_Pa; rtol=2.0e-8)
            @test isapprox(pv.P_Pa, b.P_Pa; rtol=2.0e-8)
        end
    end

    endpoint = bubble(300.0, [1.0, 0.0], binary)
    @test endpoint.converged
    if endpoint.converged && saturation.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test isapprox(endpoint.P_Pa, saturation.P_Pa; rtol=2.0e-7)
    end

    supercritical = bubble(300.0, [1.0], parameters([2]))
    @test !supercritical.converged
end