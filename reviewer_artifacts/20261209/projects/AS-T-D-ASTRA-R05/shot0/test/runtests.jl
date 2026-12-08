using Test
using TitanPCSAFT

const PARAMETERS = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.2230, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.0300, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.1100, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.7700, mass=86.1754),
)

@testset "Supplied public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    @test length(lines) == 21
    for line in lines[2:end]
        row = split(line, ','; keepempty=true)
        @testset "$(row[1])" begin
            names = isempty(row[3]) ? [String(row[2])] :
                                     [String(row[2]), String(row[3])]
            parts = [PARAMETERS[name] for name in names]
            m = [p.m for p in parts]
            sigma = [p.sigma for p in parts]
            epsilon = [p.epsilon for p in parts]
            mass = [p.mass for p in parts]
            T = parse(Float64, row[4])
            P = parse(Float64, row[5])
            x1 = parse(Float64, row[6])
            x = length(parts) == 1 ? [1.0] : [x1, 1.0 - x1]
            k = parse(Float64, row[7])
            kij = length(parts) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
            expected = parse.(Float64, row[8:12])
            state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test state.converged
            if state.converged
                @test isapprox(state.rho_mol_m3, expected[1]; rtol=5e-5, atol=0.02)
                @test isapprox(state.Z, expected[2]; rtol=5e-5, atol=6e-5)
                @test isapprox(state.Ares_J_mol, expected[3]; rtol=5e-5, atol=0.05)
                @test isapprox(state.Hres_J_mol, expected[4]; rtol=1e-4, atol=0.2)
                @test isapprox(state.Sres_J_mol_K, expected[5]; rtol=1e-4, atol=0.003)
                back = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test back.converged
                @test isapprox(back.P_Pa, P; rtol=1e-8, atol=1e-5)
                @test isapprox(back.Ares_J_mol, state.Ares_J_mol; rtol=1e-10, atol=1e-8)
            end
        end
    end
end

@testset "Thermodynamic identities and independent finite differences" begin
    T, P = 298.15, 8.0e6
    x = [0.35, 0.65]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    @test s.converged
    if s.converged
        a = s.Ares_J_mol / (R * T)
        @test isapprox(sum(x .* s.lnphi), a + s.Z - 1.0 - log(s.Z);
                       rtol=1e-10, atol=1e-11)
        @test isapprox(s.Hres_J_mol - s.Ares_J_mol - T * s.Sres_J_mol_K,
                       R * T * (s.Z - 1.0); rtol=1e-10, atol=1e-8)
        @test isapprox(s.Sres_PT_J_mol_K, s.Sres_J_mol_K + R * log(s.Z);
                       rtol=1e-12, atol=1e-12)
        @test isapprox(s.rho_mass_kg_m3,
                       s.rho_mol_m3 * sum(x .* mass) / 1000.0; rtol=1e-12)

        h = 1.0e-4
        plus = evaluate_pressure(T, s.rho_mol_m3 * (1.0 + h),
                                 x, m, sigma, epsilon, kij)
        minus = evaluate_pressure(T, s.rho_mol_m3 * (1.0 - h),
                                  x, m, sigma, epsilon, kij)
        density_derivative = (plus.Ares_J_mol - minus.Ares_J_mol) /
                             (R * T * 2.0 * h)
        @test isapprox(density_derivative, s.Z - 1.0; rtol=3e-6, atol=3e-8)

        dt = T * 1.0e-4
        plusT = evaluate_pressure(T + dt, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        minusT = evaluate_pressure(T - dt, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        aT = (plusT.Ares_J_mol / (R * (T + dt)) -
              minusT.Ares_J_mol / (R * (T - dt))) / (2.0 * dt)
        @test isapprox(s.Hres_J_mol / (R * T), -T * aT + s.Z - 1.0;
                       rtol=3e-6, atol=3e-8)

        perm = [2, 1]
        reversed = evaluate_state(T, P, x[perm], m[perm], sigma[perm],
                                  epsilon[perm], mass[perm], kij[perm, perm], "stable")
        @test reversed.converged
        if reversed.converged
            @test isapprox(reversed.rho_mol_m3, s.rho_mol_m3; rtol=1e-8)
            @test isapprox(reversed.lnphi, s.lnphi[perm]; rtol=1e-8, atol=1e-9)
            @test isapprox(reversed.Hres_J_mol, s.Hres_J_mol; rtol=1e-8)
        end
    end
end

@testset "Limits and pure-component reductions" begin
    m, sigma, epsilon, mass = [1.0], [3.7039], [150.03], [16.0425]
    k = zeros(1, 1)
    zero_state = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, k)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1.0e-6, [1.0], m, sigma, epsilon, k)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-9)
    @test abs(dilute.Ares_J_mol) < 1e-5

    pure = evaluate_state(300.0, 1e6, [1.0], m, sigma, epsilon, mass, k, "stable")
    duplicate = evaluate_state(300.0, 1e6, [0.3, 0.7], [1.0, 1.0],
                               [3.7039, 3.7039], [150.03, 150.03],
                               [16.0425, 16.0425], zeros(2, 2), "stable")
    trace = evaluate_state(300.0, 1e6, [1.0, 0.0], [1.0, 2.002],
                           [3.7039, 3.6184], [150.03, 208.11],
                           [16.0425, 44.0956], zeros(2, 2), "stable")
    @test pure.converged && duplicate.converged && trace.converged
    if pure.converged && duplicate.converged && trace.converged
        @test isapprox(duplicate.rho_mol_m3, pure.rho_mol_m3; rtol=1e-8)
        @test isapprox(trace.rho_mol_m3, pure.rho_mol_m3; rtol=1e-8)
        @test isapprox(duplicate.lnphi[1], pure.lnphi[1]; rtol=1e-8, atol=1e-9)
        @test isapprox(duplicate.lnphi[2], pure.lnphi[1]; rtol=1e-8, atol=1e-9)
        @test isapprox(trace.lnphi[1], pure.lnphi[1]; rtol=1e-8, atol=1e-9)
        @test all(isfinite, trace.lnphi)
    end
end

@testset "Cryogenic branches and binary coexistence" begin
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "vapor")
    @test liquid.converged && vapor.converged
    if liquid.converged && vapor.converged
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    end

    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test all(t -> 0.0 <= t <= 1.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.0, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(110.0, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, kij, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            residual = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
            @test maximum(abs, residual) < 1e-6
            @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
            @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
        end
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        @test endpoint.ln_fugacity_residual < 1e-6
    end
end

@testset "Input validation" begin
    m, sigma, epsilon, mass = [1.0], [3.7039], [150.03], [16.0425]
    k = zeros(1, 1)
    @test_throws ArgumentError evaluate_state(
        0.0, 1e5, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [0.9], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], m, sigma, epsilon, mass, k, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [1.0], [1.0, 2.0], sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [1.0], m, sigma, epsilon, ones(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.5, 0.5], [1.0, 1.0], [3.7, 3.7],
        [150.0, 150.0], [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_pressure(
        NaN, 10.0, [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError bubble_point(
        110.0, [1.0], m, sigma, epsilon, mass, k)
end