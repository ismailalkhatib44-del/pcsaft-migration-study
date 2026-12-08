using Test
using PCSAFT

const PARAMETERS = Dict(
    "N2" => (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.2230),
    "CH4" => (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.0300),
    "propane" => (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    "n-hexane" => (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770),
)

@testset "Supplied public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    @test length(lines) == 21
    for line in lines[2:end]
        f = split(line, ','; keepempty=true)
        identifier = String(f[1])
        T = parse(Float64, f[2])
        P = parse(Float64, f[3])
        x1 = parse(Float64, f[4])
        names = isempty(f[6]) ? [String(f[5])] : [String(f[5]), String(f[6])]
        n = length(names)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        m = [PARAMETERS[s].m for s in names]
        sigma = [PARAMETERS[s].sigma for s in names]
        epsilon = [PARAMETERS[s].epsilon for s in names]
        mass = [PARAMETERS[s].mass for s in names]
        k = zeros(n, n)
        if n == 2
            k[1, 2] = parse(Float64, f[7])
            k[2, 1] = k[1, 2]
        end
        expected = parse.(Float64, f[8:13])
        @testset "$identifier" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, expected[1]; rtol=3e-4, atol=0.05)
                @test isapprox(s.rho_mass_kg_m3, expected[2]; rtol=3e-4, atol=0.02)
                @test isapprox(s.Z, expected[3]; rtol=3e-5, atol=6e-5)
                @test isapprox(s.Ares_J_mol, expected[4]; rtol=3e-4, atol=0.03)
                @test isapprox(s.Hres_J_mol, expected[5]; rtol=3e-4, atol=0.1)
                @test isapprox(s.Sres_J_mol_K, expected[6]; rtol=3e-4, atol=0.002)
                p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
                @test p.converged
                @test isapprox(p.P_Pa, P; rtol=1e-7, atol=2e-6)
                @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol=1e-10, atol=1e-8)
                @test isapprox(s.Z, P / (s.rho_mol_m3 * R * T); rtol=1e-7)
            end
        end
    end
end

@testset "Thermodynamic identities and parameterization" begin
    T = 260.0
    rho = 600.0
    x = [0.3, 0.7]
    m = [1.3, 2.1]
    sigma = [3.2, 3.8]
    epsilon = [95.0, 215.0]
    mass = [29.0, 47.0]
    k = [0.0 0.04; 0.04 0.0]
    p = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    @test p.converged
    @test p.P_Pa > 0.0

    hr = rho * 1e-5
    pm = evaluate_pressure(T, rho - hr, x, m, sigma, epsilon, k)
    pp = evaluate_pressure(T, rho + hr, x, m, sigma, epsilon, k)
    z_derivative = 1.0 + rho * (pp.Ares_J_mol - pm.Ares_J_mol) /
                           (2.0 * hr * R * T)
    @test isapprox(p.Z, z_derivative; rtol=1e-7, atol=1e-8)

    s = evaluate_state(T, p.P_Pa, x, m, sigma, epsilon, mass, k, "vapor")
    @test s.converged
    if s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=1e-7)
        ht = T * 1e-4
        tm = evaluate_pressure(T - ht, rho, x, m, sigma, epsilon, k)
        tp = evaluate_pressure(T + ht, rho, x, m, sigma, epsilon, k)
        am = tm.Ares_J_mol / (R * (T - ht))
        ap = tp.Ares_J_mol / (R * (T + ht))
        h_fd = R * T * (-T * (ap - am) / (2.0 * ht) + s.Z - 1.0)
        @test isapprox(s.Hres_J_mol, h_fd; rtol=2e-6, atol=2e-4)
        @test isapprox(
            s.Hres_J_mol - s.Ares_J_mol - T * s.Sres_J_mol_K,
            R * T * (s.Z - 1.0); atol=1e-8, rtol=1e-10,
        )
        @test isapprox(
            s.Sres_PT_J_mol_K - s.Sres_J_mol_K,
            R * log(s.Z); atol=1e-10,
        )
        @test isapprox(
            s.Hres_J_mol - T * s.Sres_PT_J_mol_K,
            s.Gres_J_mol; atol=1e-8,
        )
        @test isapprox(
            sum(x .* s.lnphi), s.Gres_J_mol / (R * T); atol=1e-10,
        )

        swapped = evaluate_state(
            T, p.P_Pa, reverse(x), reverse(m), reverse(sigma),
            reverse(epsilon), reverse(mass), k[[2, 1], [2, 1]], "vapor",
        )
        @test swapped.converged
        if swapped.converged
            @test isapprox(swapped.rho_mol_m3, s.rho_mol_m3; rtol=1e-9)
            @test isapprox(swapped.lnphi, reverse(s.lnphi); rtol=1e-9, atol=1e-9)
        end

        heavy = evaluate_state(
            T, p.P_Pa, x, m, sigma, epsilon, 2.0 .* mass, k, "vapor",
        )
        @test heavy.converged
        if heavy.converged
            @test heavy.rho_mol_m3 == s.rho_mol_m3
            @test isapprox(heavy.rho_mass_kg_m3, 2.0 * s.rho_mass_kg_m3; rtol=1e-14)
        end
    end
end

@testset "Dilute limit and invalid inputs" begin
    x = [1.0]
    m = [0.95]
    sigma = [3.5]
    epsilon = [130.0]
    mass = [40.0]
    k = zeros(1, 1)

    zero_state = evaluate_pressure(320.0, 0.0, x, m, sigma, epsilon, k)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(320.0, 1e-7, x, m, sigma, epsilon, k)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-8)
    @test abs(dilute.Ares_J_mol) < 1e-4

    @test_throws ArgumentError evaluate_state(
        320.0, 0.0, x, m, sigma, epsilon, mass, k, "stable",
    )
    @test_throws ArgumentError evaluate_state(
        0.0, 1e5, x, m, sigma, epsilon, mass, k, "stable",
    )
    @test_throws ArgumentError evaluate_state(
        320.0, 1e5, x, m, sigma, epsilon, mass, k, "unknown",
    )
    @test_throws ArgumentError evaluate_pressure(
        320.0, -1.0, x, m, sigma, epsilon, k,
    )
    @test_throws ArgumentError evaluate_pressure(
        320.0, 1.0, [0.5], m, sigma, epsilon, k,
    )
    @test_throws ArgumentError evaluate_pressure(
        320.0, 1.0, x, [-1.0], sigma, epsilon, k,
    )
    @test_throws ArgumentError evaluate_pressure(
        320.0, 1.0, [0.5, 0.5], m, sigma, epsilon, k,
    )
    @test_throws ArgumentError evaluate_pressure(
        320.0, 1.0, [-0.1, 1.1], [1.0, 1.0], [3.5, 3.5],
        [130.0, 130.0], zeros(2, 2),
    )
    @test_throws ArgumentError evaluate_pressure(
        320.0, 1.0, [0.5, 0.5], [1.0, 1.0], [3.5, 3.5],
        [130.0, 130.0], [0.0 0.1; 0.2 0.0],
    )
    @test_throws DomainError evaluate_pressure(
        320.0, 1e9, x, m, sigma, epsilon, k,
    )
end

@testset "Titan liquid/vapor branches and bubble equilibrium" begin
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.2230, 150.0300]
    mass = [28.0134, 16.0425]
    k = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, k, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, k, "vapor")
    stable = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, k, "stable")
    @test liquid.converged
    @test vapor.converged
    @test stable.converged
    if liquid.converged && vapor.converged && stable.converged
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
        @test stable.Gres_J_mol <= min(liquid.Gres_J_mol, vapor.Gres_J_mol) + 1e-6
    end

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, k)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-12)
        @test all(y -> 0.0 < y < 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        pl = evaluate_pressure(
            110.0, bubble.rho_liquid_mol_m3, x, m, sigma, epsilon, k,
        )
        pv = evaluate_pressure(
            110.0, bubble.rho_vapor_mol_m3, bubble.y_vapor, m, sigma, epsilon, k,
        )
        @test isapprox(pl.P_Pa, bubble.P_Pa; rtol=1e-7)
        @test isapprox(pv.P_Pa, bubble.P_Pa; rtol=1e-7)
        sl = evaluate_state(
            110.0, bubble.P_Pa, x, m, sigma, epsilon, mass, k, "liquid",
        )
        sv = evaluate_state(
            110.0, bubble.P_Pa, bubble.y_vapor, m, sigma, epsilon, mass, k, "vapor",
        )
        @test sl.converged && sv.converged
        if sl.converged && sv.converged
            residual = log.(x) .+ sl.lnphi .-
                       log.(bubble.y_vapor) .- sv.lnphi
            @test maximum(abs.(residual)) <= 1e-7
        end
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        sl = evaluate_state(
            110.0, endpoint.P_Pa, [0.0, 1.0], m, sigma, epsilon, mass, k, "liquid",
        )
        sv = evaluate_state(
            110.0, endpoint.P_Pa, [0.0, 1.0], m, sigma, epsilon, mass, k, "vapor",
        )
        @test sl.converged && sv.converged
        if sl.converged && sv.converged
            @test isapprox(sl.lnphi[2], sv.lnphi[2]; atol=1e-7)
        end
    end
end