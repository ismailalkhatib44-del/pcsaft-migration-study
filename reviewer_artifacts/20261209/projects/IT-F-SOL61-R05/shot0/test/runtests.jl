using Test
using TitanPCSAFT

const COMPONENTS = [
    (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
]

@testset "Supplied public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        fields = split(line, ',')
        name = fields[1]
        T = parse(Float64, fields[2])
        P = parse(Float64, fields[3])
        i = parse(Int, fields[4])
        j = parse(Int, fields[5])
        x1 = parse(Float64, fields[6])
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1 - x1]
        m = [COMPONENTS[k].m for k in ids]
        sigma = [COMPONENTS[k].sigma for k in ids]
        epsilon = [COMPONENTS[k].epsilon for k in ids]
        mass = [COMPONENTS[k].mass for k in ids]
        kij = zeros(length(ids), length(ids))
        if ids == [1, 2]
            kij[1, 2] = kij[2, 1] = 0.03
        end
        reference = parse.(Float64, fields[7:11])
        @testset "$name" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, reference[1]; rtol=1.0e-4, atol=0.02)
                @test isapprox(s.Z, reference[2]; atol=1.0e-4)
                @test isapprox(s.Ares_J_mol, reference[3]; rtol=5.0e-4, atol=0.03)
                @test isapprox(s.Hres_J_mol, reference[4]; rtol=5.0e-4, atol=0.03)
                @test isapprox(s.Sres_J_mol_K, reference[5]; rtol=1.0e-3, atol=0.002)
                fixed = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test fixed.converged
                @test isapprox(fixed.P_Pa, P; rtol=1.0e-8)
                @test isapprox(s.Hres_J_mol - T * s.Sres_PT_J_mol_K,
                               s.Gres_J_mol; rtol=1.0e-11, atol=1.0e-9)
                @test isapprox(sum(x .* s.lnphi) * R * T,
                               s.Gres_J_mol; rtol=1.0e-11, atol=1.0e-9)
            end
        end
    end
end

@testset "Thermodynamic derivatives and symmetry" begin
    x = [0.25, 0.75]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    T, P = 298.15, 8.0e6
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        h = 1.0e-4 * T
        lower = evaluate_pressure(T - h, rho, x, m, sigma, epsilon, kij)
        upper = evaluate_pressure(T + h, rho, x, m, sigma, epsilon, kij)
        aT = (upper.Ares_J_mol / (R * (T + h)) -
              lower.Ares_J_mol / (R * (T - h))) / (2 * h)
        H = R * T * (-T * aT + s.Z - 1)
        @test isapprox(H, s.Hres_J_mol; rtol=1.0e-6, atol=1.0e-5)

        h_rho = 1.0e-4 * rho
        lower_rho = evaluate_pressure(T, rho - h_rho, x, m, sigma, epsilon, kij)
        upper_rho = evaluate_pressure(T, rho + h_rho, x, m, sigma, epsilon, kij)
        Z_from_a = 1 + rho * (upper_rho.Ares_J_mol - lower_rho.Ares_J_mol) /
                   (2 * h_rho * R * T)
        @test isapprox(Z_from_a, s.Z; rtol=1.0e-6, atol=1.0e-7)

        reverse = [2, 1]
        sr = evaluate_state(T, P, x[reverse], m[reverse], sigma[reverse],
                            epsilon[reverse], mass[reverse],
                            kij[reverse, reverse], "stable")
        @test sr.converged
        if sr.converged
            @test isapprox(sr.rho_mol_m3, rho; rtol=1.0e-10)
            @test isapprox(sr.lnphi, s.lnphi[reverse]; rtol=1.0e-10, atol=1.0e-11)
            @test isapprox(s.rho_mass_kg_m3, rho * sum(x .* mass) / 1000)
        end
    end
end

@testset "Limits and input validation" begin
    x, m, sigma, epsilon, mass, kij =
        [1.0], [1.0], [3.7039], [150.03], [16.0425], zeros(1, 1)
    zero_state = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test zero_state.converged
    @test zero_state.P_Pa == 0
    @test zero_state.Z == 1
    @test zero_state.Ares_J_mol == 0

    dilute = evaluate_state(300.0, 0.01, x, m, sigma, epsilon, mass, kij, "stable")
    @test dilute.converged
    if dilute.converged
        @test abs(dilute.Z - 1) < 1.0e-8
        @test abs(dilute.lnphi[1]) < 1.0e-8
        @test abs(dilute.Hres_J_mol) < 1.0e-4
    end
    @test_throws ArgumentError evaluate_state(0, 1e5, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300, 0, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300, 1e5, [0.5], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300, 1e5, x, m, sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(300, -1, x, m, sigma, epsilon, kij)
    @test_throws DomainError evaluate_pressure(300, 1.0e9, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300, 100, [0.5, 0.5],
        [1.0, 1.2], [3.7, 3.3], [150.0, 90.0], [0.0 0.03; 0.04 0.0])
end

@testset "Binary bubble fugacity equality" begin
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    T = 110.0
    b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0
        @test isapprox(sum(b.y_vapor), 1; atol=1.0e-14)
        @test all(t -> t > 0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        L = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        V = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, kij, "vapor")
        @test L.converged && V.converged
        if L.converged && V.converged
            residual = log.(x) .+ L.lnphi .- log.(b.y_vapor) .- V.lnphi
            @test maximum(abs.(residual)) < 1.0e-7
            @test isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-8)
            @test isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-8)
        end
    end
    endpoint = bubble_point(T, [0.0, 1.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end