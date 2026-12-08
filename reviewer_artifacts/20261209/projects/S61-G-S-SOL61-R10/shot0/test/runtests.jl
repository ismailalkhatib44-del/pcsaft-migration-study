using Test
using GrossPCSAFT

# Fixtures are confined to tests. The implementation has no compound
# database, identifier dispatch, or public-reference lookup.
const PARAMETERS = Dict(
    "N2" => (1.2414, 3.2992, 89.223, 28.0134),
    "CH4" => (1.0000, 3.7039, 150.030, 16.0425),
    "propane" => (2.0020, 3.6184, 208.110, 44.0956),
    "n-hexane" => (3.0576, 3.7983, 236.770, 86.1754)
)

@testset "Hard-sphere and dilute limits" begin
    T = 300.0
    eta = 0.2
    sigma = 3.5
    d = 0.88 * sigma
    rho = eta / ((pi / 6) * d^3 * N_A * 1.0e-30)
    p = evaluate_pressure(T, rho, [1.0], [1.0], [sigma],
                          [0.0], zeros(1, 1))
    exactZ = (1 + eta + eta^2 - eta^3) / (1 - eta)^3
    exacta = (4 * eta - 3 * eta^2) / (1 - eta)^2
    @test p.converged
    @test isapprox(p.Z, exactZ; rtol=1.0e-12)
    @test isapprox(p.Ares_J_mol, R * T * exacta; rtol=1.0e-12)

    dilute = evaluate_pressure(T, 1.0e-8, [1.0], [1.0], [3.7039],
                               [150.03], zeros(1, 1))
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-9)
    @test isapprox(dilute.P_Pa, R * T * 1.0e-8; rtol=1.0e-9)

    zero = evaluate_pressure(T, 0.0, [1.0], [1.0], [3.7039],
                             [150.03], zeros(1, 1))
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0
end

@testset "Twenty frozen public states" begin
    rows = readlines(joinpath(@__DIR__, "public_states.csv"))
    for line in rows[2:end]
        row = split(line, ',')
        identifier = row[1]
        names = row[3] == "-" ? [row[2]] : [row[2], row[3]]
        parameters = [PARAMETERS[name] for name in names]
        m = [p[1] for p in parameters]
        sigma = [p[2] for p in parameters]
        epsilon = [p[3] for p in parameters]
        mass = [p[4] for p in parameters]
        T, P, x1, interaction = parse.(Float64, row[4:7])
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        K = zeros(length(names), length(names))
        if length(names) == 2
            K[1, 2] = K[2, 1] = interaction
        end
        rho_ref, Z_ref, A_ref, H_ref, S_ref =
            parse.(Float64, row[8:12])
        @testset "$identifier" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")
            @test s.converged
            @test isapprox(s.rho_mol_m3, rho_ref; rtol=4.0e-4, atol=0.05)
            @test isapprox(s.Z, Z_ref; rtol=4.0e-4, atol=2.0e-4)
            @test isapprox(s.Ares_J_mol, A_ref; rtol=2.0e-3, atol=0.06)
            @test isapprox(s.Hres_J_mol, H_ref; rtol=4.0e-3, atol=0.13)
            @test isapprox(s.Sres_J_mol_K, S_ref; rtol=5.0e-3, atol=0.003)
            p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, K)
            @test p.converged
            @test isapprox(p.P_Pa, P; rtol=3.0e-9, atol=3.0e-7)
            @test isapprox(s.Gres_J_mol,
                           R * T * sum(x .* s.lnphi); rtol=1.0e-10,
                           atol=1.0e-8)
            @test isapprox(s.Gres_J_mol,
                           s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
                           rtol=1.0e-10, atol=1.0e-8)
        end
    end
end

@testset "Independent thermodynamic differences and component order" begin
    T, P = 298.15, 8.0e6
    x = [0.25, 0.75]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    K = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")

    dt = 0.002
    above = evaluate_pressure(T + dt, s.rho_mol_m3, x, m, sigma, epsilon, K)
    below = evaluate_pressure(T - dt, s.rho_mol_m3, x, m, sigma, epsilon, K)
    da_dT = (above.Ares_J_mol / (R * (T + dt)) -
             below.Ares_J_mol / (R * (T - dt))) / (2 * dt)
    H = R * T * (-T * da_dT + s.Z - 1)
    @test isapprox(H, s.Hres_J_mol; rtol=2.0e-7, atol=1.0e-5)

    dr = s.rho_mol_m3 * 1.0e-4
    dense = evaluate_pressure(T, s.rho_mol_m3 + dr, x, m, sigma, epsilon, K)
    light = evaluate_pressure(T, s.rho_mol_m3 - dr, x, m, sigma, epsilon, K)
    dA_drho = (dense.Ares_J_mol - light.Ares_J_mol) / (2 * dr)
    @test isapprox(1 + s.rho_mol_m3 * dA_drho / (R * T), s.Z;
                   rtol=3.0e-7, atol=1.0e-8)

    permuted = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                              reverse(epsilon), reverse(mass), K[[2, 1], [2, 1]],
                              "stable")
    @test isapprox(permuted.rho_mol_m3, s.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(permuted.Hres_J_mol, s.Hres_J_mol; rtol=1.0e-10)
    @test all(isapprox.(permuted.lnphi, reverse(s.lnphi);
                        rtol=1.0e-9, atol=1.0e-10))
end

@testset "Binary bubble and pure endpoint" begin
    T = 300.0
    x = [0.4, 0.6]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    K = zeros(2, 2)
    b = bubble_point(T, x, m, sigma, epsilon, mass, K)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0
        @test all(y -> 0 <= y <= 1, b.y_vapor)
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, K, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon,
                           mass, K, "vapor")
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(b.y_vapor) .- v.lnphi)) < 2.0e-6
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=2.0e-5)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=2.0e-5)
    end

    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, mass, K)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        l = evaluate_state(T, endpoint.P_Pa, [1.0], m[1:1], sigma[1:1],
                           epsilon[1:1], mass[1:1], zeros(1, 1), "liquid")
        v = evaluate_state(T, endpoint.P_Pa, [1.0], m[1:1], sigma[1:1],
                           epsilon[1:1], mass[1:1], zeros(1, 1), "vapor")
        @test abs(l.lnphi[1] - v.lnphi[1]) < 1.0e-7
    end
end

@testset "Input rejection" begin
    @test_throws DomainError evaluate_pressure(
        0.0, 100.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws DomainError evaluate_state(
        300.0, 0.0, [1.0], [1.0], [3.7], [150.0],
        [16.0], zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.6, 0.6], [1.0, 2.0], [3.7, 3.8],
        [150.0, 200.0], zeros(2, 2))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], [1.0, 2.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 2.0], [3.7, 3.8],
        [150.0, 200.0], [0.0 0.1; 0.0 0.0])
end