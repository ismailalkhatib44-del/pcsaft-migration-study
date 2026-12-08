using Test
using PCSAFT

const PARAMETERS = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

@testset "Frozen public reference" begin
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in rows[2:end]
        fields = split(line, ','; keepempty=true)
        case_id = fields[1]
        T = parse(Float64, fields[2])
        P = parse(Float64, fields[3])
        x1 = parse(Float64, fields[4])
        names = isempty(fields[6]) ? [fields[5]] : [fields[5], fields[6]]
        parameters = [PARAMETERS[String(name)] for name in names]
        n = length(parameters)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        m = [p.m for p in parameters]
        sigma = [p.sigma for p in parameters]
        epsilon = [p.epsilon for p in parameters]
        mass = [p.mass for p in parameters]
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = kij[2, 1] = parse(Float64, fields[7])
        end
        expected = parse.(Float64, fields[8:12])
        @testset "$case_id" begin
            state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test state.converged
            if state.converged
                @test isapprox(state.rho_mol_m3, expected[1]; rtol=3e-4, atol=0.02)
                @test isapprox(state.Z, expected[2]; rtol=0.0, atol=3e-4)
                @test isapprox(state.Ares_J_mol, expected[3]; rtol=1e-3, atol=0.15)
                @test isapprox(state.Hres_J_mol, expected[4]; rtol=1e-3, atol=0.3)
                @test isapprox(state.Sres_J_mol_K, expected[5]; rtol=5e-3, atol=0.003)
                pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma,
                                             epsilon, kij)
                @test pressure.converged
                @test isapprox(pressure.P_Pa, P; rtol=3e-9)
                @test isapprox(pressure.Ares_J_mol, state.Ares_J_mol;
                               rtol=2e-12, atol=1e-9)
                g = state.Ares_J_mol +
                    R * T * (state.Z - 1.0 - log(state.Z))
                @test isapprox(R * T * sum(x .* state.lnphi), g;
                               rtol=2e-11, atol=1e-8)
                # Returned entropy uses the same T,v ideal-gas reference.
                @test isapprox(state.Hres_J_mol - T * state.Sres_J_mol_K,
                               state.Ares_J_mol + R * T * (state.Z - 1.0);
                               rtol=2e-11, atol=1e-8)
                # A.47 converts it to the same T,P reference used by Gres.
                s_tp = state.Sres_J_mol_K + R * log(state.Z)
                @test isapprox(state.Hres_J_mol - T * s_tp,
                               g; rtol=2e-11, atol=1e-8)
            end
        end
    end
end

@testset "Dilute and zero-density limits" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    k = zeros(1, 1)
    zero_state = evaluate_pressure(298.15, 0.0, [1.0], m, sigma, epsilon, k)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_pressure(298.15, 1.0e-6, [1.0], m, sigma, epsilon, k)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-9)
    @test isapprox(dilute.P_Pa, 1.0e-6 * R * 298.15; rtol=1e-9)
    @test abs(dilute.Ares_J_mol) < 1e-5
end

@testset "Independent thermodynamic derivative checks" begin
    T = 298.15
    rho = 4800.0
    x = [0.4, 0.6]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    k = [0.0 0.03; 0.03 0.0]
    q = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    @test q.converged
    dr = rho * 1e-4
    ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, k).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, k).Ares_J_mol
    @test isapprox(q.Z, 1.0 + rho * (ap - am) / (2dr * R * T);
                   rtol=3e-7, atol=3e-8)
    state = evaluate_state(T, q.P_Pa, x, m, sigma, epsilon, mass, k, "stable")
    @test state.converged
    if state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=3e-9)
        dt = 0.002
        a_plus = evaluate_pressure(T + dt, rho, x, m, sigma,
                                  epsilon, k).Ares_J_mol
        a_minus = evaluate_pressure(T - dt, rho, x, m, sigma,
                                   epsilon, k).Ares_J_mol
        ar_plus = a_plus / (R * (T + dt))
        ar_minus = a_minus / (R * (T - dt))
        da_dT = (ar_plus - ar_minus) / (2dt)
        h_fd = R * T * (-T * da_dT + q.Z - 1.0)
        @test isapprox(state.Hres_J_mol, h_fd; rtol=3e-7, atol=1e-5)
        # At fixed molar volume, Sres = -(d Ares / dT).
        s_fd = -(a_plus - a_minus) / (2dt)
        @test isapprox(state.Sres_J_mol_K, s_fd; rtol=3e-7, atol=1e-7)
    end
end

@testset "Component permutation and zero fractions" begin
    T, P = 298.15, 8.0e6
    x = [0.25, 0.75]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    k = [0.0 0.03; 0.03 0.0]
    a = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    order = [2, 1]
    b = evaluate_state(T, P, x[order], m[order], sigma[order],
                       epsilon[order], mass[order], k[order, order], "stable")
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=2e-9)
        @test isapprox(a.Hres_J_mol, b.Hres_J_mol; rtol=2e-10)
        @test all(isapprox.(a.lnphi, b.lnphi[order]; rtol=2e-9, atol=1e-10))
    end
    endpoint = evaluate_state(T, P, [0.0, 1.0], m, sigma,
                              epsilon, mass, k, "stable")
    pure = evaluate_state(T, P, [1.0], [m[2]], [sigma[2]],
                          [epsilon[2]], [mass[2]], zeros(1, 1), "stable")
    @test endpoint.converged && pure.converged
    if endpoint.converged && pure.converged
        @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=2e-9)
        @test isapprox(endpoint.lnphi[2], pure.lnphi[1]; atol=1e-10)
        @test all(isfinite, endpoint.lnphi)
    end
    # Segment numbers below one occur in the supplied paper's argon parameters.
    argon = evaluate_state(298.15, 1e6, [1.0], [0.9285], [3.4784],
                           [122.23], [39.948], zeros(1, 1), "stable")
    @test argon.converged
end

function check_bubble(T, x, m, sigma, epsilon, mass, k)
    b = bubble_point(T, x, m, sigma, epsilon, mass, k)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=2e-14)
        @test all(q -> q >= 0.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x, m, sigma, epsilon, k)
        pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor,
                               m, sigma, epsilon, k)
        @test pl.converged && pv.converged
        @test isapprox(pl.P_Pa, b.P_Pa; rtol=3e-9)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol=3e-9)
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma,
                           epsilon, mass, k, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            for i in eachindex(x)
                if x[i] > 0.0
                    residual = log(x[i]) + l.lnphi[i] -
                               log(b.y_vapor[i]) - v.lnphi[i]
                    @test abs(residual) < 3e-8
                end
            end
        end
    end
    return b
end

@testset "Pure saturation, density branches, and binary bubble points" begin
    m = [1.0, 1.0]
    sigma = [3.7039, 3.7039]
    epsilon = [150.03, 150.03]
    mass = [16.0425, 16.0425]
    k = zeros(2, 2)
    b = check_bubble(150.0, [0.3, 0.7], m, sigma, epsilon, mass, k)
    if b.converged
        @test isapprox(b.y_vapor[1], 0.3; atol=2e-8)
        liquid = evaluate_state(150.0, b.P_Pa * 1.02, [0.3, 0.7],
                                m, sigma, epsilon, mass, k, "liquid")
        stable = evaluate_state(150.0, b.P_Pa * 1.02, [0.3, 0.7],
                                m, sigma, epsilon, mass, k, "stable")
        @test liquid.converged && stable.converged
        if liquid.converged && stable.converged
            @test isapprox(liquid.rho_mol_m3, stable.rho_mol_m3; rtol=3e-9)
        end
    end
    check_bubble(150.0, [1.0, 0.0], m, sigma, epsilon, mass, k)
    check_bubble(110.0, [0.25, 0.75], [1.2414, 1.0],
                 [3.2992, 3.7039], [89.223, 150.03],
                 [28.0134, 16.0425], [0.0 0.03; 0.03 0.0])
    failed = bubble_point(400.0, [1.0], [1.0], [3.7039], [150.03],
                          [16.0425], zeros(1, 1))
    @test !failed.converged
end

@testset "Invalid input rejection" begin
    m, sigma, epsilon, mass = [1.0], [3.7039], [150.03], [16.0425]
    k = zeros(1, 1)
    @test_throws ArgumentError evaluate_state(0.0, 1e6, [1.0], m, sigma,
                                              epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(298.15, -1.0, [1.0], m, sigma,
                                              epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(298.15, 1e6, [0.8], m, sigma,
                                              epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(298.15, 1e6, [1.0], m, sigma,
                                              epsilon, mass, k, "other")
    @test_throws ArgumentError evaluate_pressure(298.15, -1.0, [1.0],
                                                 m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(298.15, 1e9, [1.0],
                                                 m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(298.15, 100.0, [0.5, 0.5],
                                                 [1.0, 2.0], [3.7, 3.6],
                                                 [150.0, 208.0],
                                                 [0.0 0.03; 0.0 0.0])
end