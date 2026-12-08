using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

const COMPONENTS = Dict(
    "N2" => (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    "CH4" => (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    "propane" => (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    "n-hexane" => (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770),
)

@testset "Supplied public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    @test length(lines) - 1 == 20
    for line in lines[2:end]
        f = split(line, ','; keepempty=true)
        @testset "$(f[1])" begin
            T = parse(Float64, f[2]) + 273.15
            P = parse(Float64, f[3]) * 1.0e5
            names = isempty(f[6]) ? [String(f[5])] : [String(f[5]), String(f[6])]
            c = [COMPONENTS[name] for name in names]
            n = length(c)
            x1 = parse(Float64, f[4])
            x = n == 1 ? [1.0] : [x1, 1.0 - x1]
            m = [v.m for v in c]
            sigma = [v.sigma for v in c]
            epsilon = [v.epsilon for v in c]
            masses = [v.mass for v in c]
            kij = zeros(n, n)
            if n == 2
                kij[1, 2] = parse(Float64, f[7])
                kij[2, 1] = kij[1, 2]
            end
            state = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
            @test state.converged
            if state.converged
                @test isapprox(state.rho_mol_m3, parse(Float64, f[8]); rtol=3e-4, atol=0.02)
                @test isapprox(state.mass_density_kg_m3, parse(Float64, f[9]); rtol=5e-4, atol=0.02)
                @test isapprox(state.Z, parse(Float64, f[10]); rtol=1e-4, atol=1.5e-4)
                @test isapprox(state.Ares_J_mol, parse(Float64, f[11]); rtol=5e-4, atol=0.03)
                @test isapprox(state.Hres_J_mol, parse(Float64, f[12]); rtol=5e-4, atol=0.08)
                @test isapprox(state.Sres_J_mol_K, parse(Float64, f[13]); rtol=8e-4, atol=0.001)

                fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test fixed.converged
                @test isapprox(fixed.P_Pa, P; rtol=3e-8, atol=3e-6)
                @test isapprox(fixed.Z, state.Z; rtol=1e-11, atol=1e-12)
                @test isapprox(
                    state.Gres_J_mol,
                    state.Hres_J_mol - T * state.Sres_TP_J_mol_K;
                    rtol=1e-10, atol=1e-8)
                @test isapprox(
                    state.Gres_J_mol,
                    PCSAFT.R * T * sum(x .* state.lnphi);
                    rtol=1e-10, atol=1e-8)
            end
        end
    end
end

@testset "Limits and input validation" begin
    m, sigma, epsilon = [1.0], [3.7039], [150.03]
    kij = zeros(1, 1)
    zero_density = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, kij)
    @test zero_density.converged
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1e-8, [1.0], m, sigma, epsilon, kij)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-9)
    @test abs(dilute.Ares_J_mol) < 1e-6

    # Independent Carnahan-Starling limit: m = 1, negligible attraction.
    T = 300.0
    eta = 0.2
    sig = 3.0
    epsk = 1.0e-10
    diameter = sig * (1.0 - 0.12 * exp(-3.0 * epsk / T))
    rho = eta / ((pi / 6.0) * diameter^3 * PCSAFT.NUMBER_FACTOR)
    hs = evaluate_pressure(T, rho, [1.0], [1.0], [sig], [epsk], zeros(1, 1))
    @test hs.converged
    @test isapprox(hs.Z, (1 + eta + eta^2 - eta^3) / (1 - eta)^3; atol=1e-9)
    @test isapprox(hs.Ares_J_mol / (PCSAFT.R * T),
                   (4eta - 3eta^2) / (1 - eta)^2; atol=1e-9)

    @test_throws ArgumentError evaluate_pressure(-1.0, 1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.9], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], [0.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], m, sigma, epsilon, zeros(2, 2))
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], m, sigma, epsilon, [16.0425], kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], m, sigma, epsilon, [16.0425], kij, "unknown")
end

@testset "Derivative and permutation checks" begin
    T, rho = 430.0, 3000.0
    x = [0.3, 0.7]
    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    masses = [16.0425, 44.0956]
    kij = [0.0 0.017; 0.017 0.0]

    energy(temp, density, composition) =
        evaluate_pressure(temp, density, composition, m, sigma, epsilon, kij).Ares_J_mol /
        (PCSAFT.R * temp)

    fixed = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    @test fixed.converged
    hr = rho * 1e-4
    ar = (-energy(T, rho + 2hr, x) + 8energy(T, rho + hr, x) -
          8energy(T, rho - hr, x) + energy(T, rho - 2hr, x)) / (12hr)
    @test isapprox(fixed.Z, 1.0 + rho * ar; rtol=1e-7, atol=1e-8)

    state = evaluate_state(T, fixed.P_Pa, x, m, sigma, epsilon, masses, kij, "stable")
    @test state.converged
    if state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=1e-7)
        ht = 0.02
        at = (-energy(T + 2ht, rho, x) + 8energy(T + ht, rho, x) -
              8energy(T - ht, rho, x) + energy(T - 2ht, rho, x)) / (12ht)
        expected_h = PCSAFT.R * T * (-T * at + fixed.Z - 1.0)
        @test isapprox(state.Hres_J_mol, expected_h; rtol=1e-7, atol=1e-5)

        hx = 1e-5
        ap = energy(T, rho, [x[1] + hx, x[2] - hx])
        am = energy(T, rho, [x[1] - hx, x[2] + hx])
        @test isapprox(state.lnphi[1] - state.lnphi[2],
                       (ap - am) / (2hx); rtol=2e-6, atol=2e-7)

        p = [2, 1]
        reversed = evaluate_state(
            T, fixed.P_Pa, x[p], m[p], sigma[p], epsilon[p],
            masses[p], kij[p, p], "stable")
        @test reversed.converged
        if reversed.converged
            @test isapprox(reversed.rho_mol_m3, state.rho_mol_m3; rtol=1e-8)
            @test isapprox(reversed.Hres_J_mol, state.Hres_J_mol; rtol=1e-8)
            @test all(isapprox.(reversed.lnphi, state.lnphi[p]; rtol=1e-8, atol=1e-9))
        end
    end
end

@testset "Zero mole fraction" begin
    pure = evaluate_state(
        300.0, 1e6, [1.0], [1.0], [3.7039], [150.03],
        [16.0425], zeros(1, 1), "stable")
    mixture = evaluate_state(
        300.0, 1e6, [1.0, 0.0], [1.0, 1.2414], [3.7039, 3.2992],
        [150.03, 89.223], [16.0425, 28.0134],
        [0.0 0.03; 0.03 0.0], "stable")
    @test pure.converged && mixture.converged
    if pure.converged && mixture.converged
        @test isapprox(pure.rho_mol_m3, mixture.rho_mol_m3; rtol=1e-9)
        @test isapprox(pure.lnphi[1], mixture.lnphi[1]; rtol=1e-9, atol=1e-10)
        @test all(isfinite, mixture.lnphi)
    end
end

@testset "Bubble point consistency" begin
    T = 300.0
    x = [0.5, 0.5]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    masses = [44.0956, 86.1754]
    kij = zeros(2, 2)
    bubble = bubble_point(T, x, m, sigma, epsilon, masses, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test all(v -> v > 0.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(T, bubble.P_Pa, x, m, sigma, epsilon, masses, kij, "liquid")
        vapor = evaluate_state(T, bubble.P_Pa, bubble.y_vapor, m, sigma, epsilon, masses, kij, "vapor")
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            residual = log.(x) .+ liquid.lnphi .-
                       log.(bubble.y_vapor) .- vapor.lnphi
            @test maximum(abs.(residual)) < 1e-6
        end
    end

    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, masses, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        @test endpoint.max_log_fugacity_residual < 2e-8
    end
end