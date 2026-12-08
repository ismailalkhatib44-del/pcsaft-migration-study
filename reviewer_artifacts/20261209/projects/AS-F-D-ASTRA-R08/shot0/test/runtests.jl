using Test
using PCSAFT

# These supplied fixture parameters are used only in tests.
const PARAMETERS = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(names)
    return ([PARAMETERS[s].m for s in names],
            [PARAMETERS[s].sigma for s in names],
            [PARAMETERS[s].epsilon for s in names],
            [PARAMETERS[s].mass for s in names])
end

@testset "Supplied public reference" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        fields = split(line, ','; keepempty=true)
        id = fields[1]
        T = parse(Float64, fields[2])
        P = parse(Float64, fields[3])
        x1 = parse(Float64, fields[4])
        names = isempty(fields[6]) ? [fields[5]] : [fields[5], fields[6]]
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        m, sigma, epsilon, mass = parameters(names)
        kij = zeros(length(names), length(names))
        if length(names) == 2
            kij[1, 2] = kij[2, 1] = parse(Float64, fields[7])
        end
        expected = parse.(Float64, fields[8:12])
        @testset "$id" begin
            state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test state.converged
            if state.converged
                # The table contains displayed, rounded external results.
                @test isapprox(state.rho_mol_m3, expected[1]; rtol=5e-5, atol=0.02)
                @test isapprox(state.Z, expected[2]; rtol=1e-4, atol=6e-5)
                @test isapprox(state.Ares_J_mol, expected[3]; rtol=3e-4, atol=0.02)
                @test isapprox(state.Hres_J_mol, expected[4]; rtol=5e-4, atol=0.2)
                @test isapprox(state.Sres_J_mol_K, expected[5]; rtol=5e-4, atol=0.005)
                pressure = evaluate_pressure(T, state.rho_mol_m3,
                                             x, m, sigma, epsilon, kij)
                @test pressure.converged
                @test isapprox(pressure.P_Pa, P; rtol=3e-8)
                @test isapprox(pressure.Z, state.Z; rtol=1e-12)
                @test isapprox(sum(x .* state.lnphi),
                               state.Gres_J_mol / (R * T); atol=2e-11)
            end
        end
    end
end

@testset "Limits and input validation" begin
    m, sigma, epsilon, mass = parameters(["CH4"])
    kij = zeros(1, 1)
    empty_density = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, kij)
    @test empty_density.converged
    @test empty_density.P_Pa == 0.0
    @test empty_density.Z == 1.0
    @test empty_density.Ares_J_mol == 0.0

    dilute = evaluate_state(500.0, 0.001, [1.0], m, sigma, epsilon,
                            mass, kij, "vapor")
    @test dilute.converged
    if dilute.converged
        @test isapprox(dilute.rho_mol_m3, 0.001 / (R * 500.0); rtol=1e-7)
        @test abs(dilute.Z - 1.0) < 1e-7
        @test abs(dilute.lnphi[1]) < 1e-7
    end

    @test_throws ArgumentError evaluate_state(0.0, 1e5, [1.0],
        m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0],
        m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.8],
        m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0],
        m, sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0],
        m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1000.0, [1.0],
        [-1.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1000.0, [1.0],
        m, [3.7, 3.8], epsilon, kij)
    @test_throws DomainError evaluate_pressure(300.0, 1e9, [1.0],
        m, sigma, epsilon, kij)

    m2, s2, e2, mass2 = parameters(["CH4", "propane"])
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.5, 0.5],
        m2, s2, e2, mass2, [0.0 0.1; 0.2 0.0], "stable")
    @test_throws ArgumentError bubble_point(300.0, [-0.1, 1.1],
        m2, s2, e2, mass2, zeros(2, 2))
end

@testset "Independent thermodynamic derivative checks" begin
    T = 330.0
    P = 4.0e6
    x = [0.4, 0.6]
    m, sigma, epsilon, mass = parameters(["CH4", "propane"])
    kij = [0.0 0.017; 0.017 0.0]
    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    @test state.converged
    if state.converged
        rho = state.rho_mol_m3
        reduced(t, r, xx) =
            evaluate_pressure(t, r, xx, m, sigma, epsilon, kij).Ares_J_mol / (R * t)
        dr = 1e-4 * rho
        da_dr = (reduced(T, rho + dr, x) - reduced(T, rho - dr, x)) / (2dr)
        @test isapprox(state.Z, 1.0 + rho * da_dr; rtol=2e-6, atol=2e-7)

        dt = 0.002
        da_dt = (reduced(T + dt, rho, x) - reduced(T - dt, rho, x)) / (2dt)
        h_numeric = R * T * (-T * da_dt + state.Z - 1.0)
        @test isapprox(state.Hres_J_mol, h_numeric; rtol=2e-6, atol=2e-4)
        @test isapprox(state.Sres_TP_J_mol_K,
                       state.Sres_J_mol_K + R * log(state.Z); atol=1e-11)
        @test isapprox(state.Hres_J_mol,
                       state.Ares_J_mol + T * state.Sres_J_mol_K +
                       R * T * (state.Z - 1.0); atol=1e-9)

        # Differentiate extensive Ares/(RT) with respect to component amounts,
        # keeping T and total volume fixed, independently of the core's x derivatives.
        dn = 1e-6
        for k in eachindex(x)
            np = copy(x)
            nm = copy(x)
            np[k] += dn
            nm[k] -= dn
            sp = sum(np)
            sm = sum(nm)
            fp = sp * reduced(T, rho * sp, np ./ sp)
            fm = sm * reduced(T, rho * sm, nm ./ sm)
            mu_numeric = (fp - fm) / (2dn)
            @test isapprox(mu_numeric, state.lnphi[k] + log(state.Z);
                           rtol=2e-6, atol=2e-7)
        end

        reverse_state = evaluate_state(T, P, reverse(x), reverse(m),
            reverse(sigma), reverse(epsilon), reverse(mass),
            kij[[2, 1], [2, 1]], "stable")
        @test reverse_state.converged
        if reverse_state.converged
            @test isapprox(state.rho_mol_m3, reverse_state.rho_mol_m3; rtol=1e-10)
            @test isapprox(state.Ares_J_mol, reverse_state.Ares_J_mol; rtol=1e-10)
            @test isapprox(state.lnphi, reverse(reverse_state.lnphi); rtol=1e-9)
        end
    end
end

@testset "Pure-component limit of a binary model" begin
    m, sigma, epsilon, mass = parameters(["CH4", "propane"])
    binary = evaluate_state(300.0, 2e6, [1.0, 0.0],
        m, sigma, epsilon, mass, [0.0 0.03; 0.03 0.0], "stable")
    pure = evaluate_state(300.0, 2e6, [1.0],
        m[1:1], sigma[1:1], epsilon[1:1], mass[1:1], zeros(1, 1), "stable")
    @test binary.converged && pure.converged
    if binary.converged && pure.converged
        @test isapprox(binary.rho_mol_m3, pure.rho_mol_m3; rtol=1e-10)
        @test isapprox(binary.Ares_J_mol, pure.Ares_J_mol; rtol=1e-10)
        @test isapprox(binary.lnphi[1], pure.lnphi[1]; atol=1e-10)
    end
end

function check_bubble(T, x, m, sigma, epsilon, mass, kij)
    bubble = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test all(t -> t >= 0.0, bubble.y_vapor)
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-12)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        lp = evaluate_pressure(T, bubble.rho_liquid_mol_m3,
                               x, m, sigma, epsilon, kij)
        vp = evaluate_pressure(T, bubble.rho_vapor_mol_m3,
                               bubble.y_vapor, m, sigma, epsilon, kij)
        @test isapprox(lp.P_Pa, bubble.P_Pa; rtol=2e-6, atol=1e-3)
        @test isapprox(vp.P_Pa, bubble.P_Pa; rtol=2e-6, atol=1e-3)
        liquid = evaluate_state(T, bubble.P_Pa, x,
                                m, sigma, epsilon, mass, kij, "liquid")
        vapor = evaluate_state(T, bubble.P_Pa, bubble.y_vapor,
                               m, sigma, epsilon, mass, kij, "vapor")
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            for i in eachindex(x)
                if x[i] > 0.0
                    @test abs(log(x[i]) + liquid.lnphi[i] -
                              log(bubble.y_vapor[i]) - vapor.lnphi[i]) < 3e-6
                end
            end
        end
    end
    return bubble
end

@testset "Phase-equilibrium closure" begin
    m, sigma, epsilon, mass = parameters(["CH4"])
    check_bubble(150.0, [1.0], m, sigma, epsilon, mass, zeros(1, 1))

    m, sigma, epsilon, mass = parameters(["propane", "n-hexane"])
    check_bubble(300.0, [0.5, 0.5], m, sigma, epsilon, mass, zeros(2, 2))

    m, sigma, epsilon, mass = parameters(["CH4", "propane"])
    endpoint = check_bubble(150.0, [1.0, 0.0], m, sigma, epsilon,
                            mass, [0.0 0.03; 0.03 0.0])
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
    end
end