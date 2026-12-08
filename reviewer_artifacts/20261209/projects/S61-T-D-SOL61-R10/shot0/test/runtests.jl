using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

const COMPONENTS = Dict(
    "N2" => (28.0134, 1.2414, 3.2992, 89.2230),
    "CH4" => (16.0425, 1.0000, 3.7039, 150.0300),
    "propane" => (44.0956, 2.0020, 3.6184, 208.1100),
    "n-hexane" => (86.1754, 3.0576, 3.7983, 236.7700)
)

function fixture_parameters(system, x1)
    names = split(system, "/")
    mass = [COMPONENTS[String(name)][1] for name in names]
    m = [COMPONENTS[String(name)][2] for name in names]
    sigma = [COMPONENTS[String(name)][3] for name in names]
    epsilon = [COMPONENTS[String(name)][4] for name in names]
    x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
    kij = zeros(length(names), length(names))
    if system == "N2/CH4"
        kij[1, 2] = 0.03
        kij[2, 1] = 0.03
    end
    return (x=x, m=m, sigma=sigma, epsilon=epsilon, mass=mass, kij=kij)
end

@testset "Supplied public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    @test length(lines) == 21
    for line in lines[2:end]
        fields = split(line, ",")
        T = parse(Float64, fields[3])
        P = parse(Float64, fields[4])
        x1 = parse(Float64, fields[5])
        p = fixture_parameters(fields[2], x1)
        expected = parse.(Float64, fields[6:10])
        @testset "$(fields[1])" begin
            s = evaluate_state(T, P, p.x, p.m, p.sigma, p.epsilon,
                               p.mass, p.kij, "stable")
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, expected[1]; rtol=3e-4, atol=0.03)
                @test isapprox(s.Z, expected[2]; rtol=0.0, atol=7e-5)
                @test isapprox(s.Ares_J_mol, expected[3]; rtol=5e-4, atol=0.08)
                @test isapprox(s.Hres_J_mol, expected[4]; rtol=5e-4, atol=0.10)
                @test isapprox(s.Sres_J_mol_K, expected[5]; rtol=5e-4, atol=0.003)
                q = evaluate_pressure(T, s.rho_mol_m3, p.x, p.m,
                                      p.sigma, p.epsilon, p.kij)
                @test q.converged
                @test isapprox(q.P_Pa, P; rtol=2e-8)
                @test isapprox(q.Ares_J_mol, s.Ares_J_mol; rtol=2e-9, atol=1e-8)
                @test length(s.lnphi) == length(p.x)
            end
        end
    end
end

@testset "Thermodynamic derivatives and references" begin
    p = fixture_parameters("N2/CH4", 0.25)
    T = 298.15
    rho = 2000.0
    q = evaluate_pressure(T, rho, p.x, p.m, p.sigma, p.epsilon, p.kij)
    @test q.converged
    s = evaluate_state(T, q.P_Pa, p.x, p.m, p.sigma, p.epsilon,
                       p.mass, p.kij, "stable")
    @test s.converged
    @test isapprox(s.rho_mol_m3, rho; rtol=2e-8)

    dr = rho * 1e-5
    minus = evaluate_pressure(T, rho - dr, p.x, p.m, p.sigma, p.epsilon, p.kij)
    plus = evaluate_pressure(T, rho + dr, p.x, p.m, p.sigma, p.epsilon, p.kij)
    Zfd = 1.0 + rho * (plus.Ares_J_mol - minus.Ares_J_mol) /
          (2.0 * dr * PCSAFT.R * T)
    @test isapprox(q.Z, Zfd; rtol=2e-7, atol=2e-7)

    dt = T * 1e-4
    colder = evaluate_pressure(T - dt, rho, p.x, p.m, p.sigma, p.epsilon, p.kij)
    hotter = evaluate_pressure(T + dt, rho, p.x, p.m, p.sigma, p.epsilon, p.kij)
    Hfd = q.Ares_J_mol -
          T * (hotter.Ares_J_mol - colder.Ares_J_mol) / (2.0 * dt) +
          PCSAFT.R * T * (q.Z - 1.0)
    @test isapprox(s.Hres_J_mol, Hfd; rtol=3e-6, atol=0.002)
    @test isapprox(s.Hres_J_mol - s.Ares_J_mol -
                   PCSAFT.R * T * (s.Z - 1.0),
                   T * s.Sres_J_mol_K; rtol=2e-10, atol=1e-7)
    @test isapprox(s.Sres_PT_J_mol_K,
                   s.Sres_J_mol_K + PCSAFT.R * log(s.Z); atol=1e-12)
    @test isapprox(sum(p.x .* s.lnphi),
                   s.Ares_J_mol / (PCSAFT.R * T) + s.Z - 1.0 - log(s.Z);
                   atol=1e-10)

    # Differentiate the total residual Helmholtz energy with respect to
    # mole numbers at fixed volume, independently of the internal x gradient.
    volume = 1.0 / rho
    function total_reduced_helmholtz(amounts)
        N = sum(amounts)
        fractions = amounts ./ N
        r = N / volume
        z = evaluate_pressure(T, r, fractions, p.m, p.sigma, p.epsilon, p.kij)
        return N * z.Ares_J_mol / (PCSAFT.R * T)
    end
    dn = 1e-6
    for i in 1:2
        lower = copy(p.x)
        upper = copy(p.x)
        lower[i] -= dn
        upper[i] += dn
        mu_fd = (total_reduced_helmholtz(upper) -
                 total_reduced_helmholtz(lower)) / (2.0 * dn)
        @test isapprox(mu_fd, s.lnphi[i] + log(s.Z); rtol=2e-6, atol=1e-6)
    end
end

@testset "Order invariance and limits" begin
    p = fixture_parameters("N2/CH4", 0.3)
    a = evaluate_state(298.15, 8e6, p.x, p.m, p.sigma, p.epsilon,
                       p.mass, p.kij, "stable")
    order = [2, 1]
    b = evaluate_state(298.15, 8e6, p.x[order], p.m[order],
                       p.sigma[order], p.epsilon[order], p.mass[order],
                       p.kij[order, order], "stable")
    @test a.converged && b.converged
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-9)
    @test isapprox(a.Ares_J_mol, b.Ares_J_mol; rtol=1e-9)
    @test isapprox(a.Hres_J_mol, b.Hres_J_mol; rtol=1e-9)
    @test isapprox(a.lnphi[order], b.lnphi; rtol=1e-9, atol=1e-10)

    zero_density = evaluate_pressure(298.15, 0.0, p.x, p.m,
                                     p.sigma, p.epsilon, p.kij)
    @test zero_density.converged
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0
    dilute = evaluate_pressure(298.15, 1e-8, p.x, p.m,
                               p.sigma, p.epsilon, p.kij)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-9)
    @test abs(dilute.Ares_J_mol) < 1e-6

    pure = fixture_parameters("CH4", 1.0)
    endmember = fixture_parameters("N2/CH4", 0.0)
    q1 = evaluate_pressure(298.15, 1000.0, pure.x, pure.m,
                           pure.sigma, pure.epsilon, pure.kij)
    q2 = evaluate_pressure(298.15, 1000.0, endmember.x, endmember.m,
                           endmember.sigma, endmember.epsilon, endmember.kij)
    @test isapprox(q1.P_Pa, q2.P_Pa; rtol=1e-12)
    @test isapprox(q1.Ares_J_mol, q2.Ares_J_mol; rtol=1e-12)
end

@testset "Binary equilibrium" begin
    p = fixture_parameters("N2/CH4", 0.2)
    b = bubble_point(110.0, p.x, p.m, p.sigma, p.epsilon, p.mass, p.kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test all(y -> 0.0 < y < 1.0, b.y_vapor)
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-12)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 * (1.0 + 1e-5)
        liquid = evaluate_state(110.0, b.P_Pa, p.x, p.m, p.sigma,
                                p.epsilon, p.mass, p.kij, "liquid")
        vapor = evaluate_state(110.0, b.P_Pa, b.y_vapor, p.m, p.sigma,
                               p.epsilon, p.mass, p.kij, "vapor")
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            residual = log.(p.x) .+ liquid.lnphi .-
                       log.(b.y_vapor) .- vapor.lnphi
            @test maximum(abs.(residual)) < 5e-8
            @test isapprox(liquid.rho_mol_m3, b.rho_liquid_mol_m3; rtol=2e-8)
            @test isapprox(vapor.rho_mol_m3, b.rho_vapor_mol_m3; rtol=2e-8)
        end
    end

    endpoint = fixture_parameters("N2/CH4", 0.0)
    pure_bubble = bubble_point(110.0, endpoint.x, endpoint.m, endpoint.sigma,
                               endpoint.epsilon, endpoint.mass, endpoint.kij)
    @test pure_bubble.converged
    if pure_bubble.converged
        @test pure_bubble.y_vapor == [0.0, 1.0]
        @test pure_bubble.rho_liquid_mol_m3 > pure_bubble.rho_vapor_mol_m3
    end
    no_saturation = bubble_point(400.0, endpoint.x, endpoint.m, endpoint.sigma,
                                 endpoint.epsilon, endpoint.mass, endpoint.kij)
    @test !no_saturation.converged
end

@testset "Invalid inputs" begin
    p = fixture_parameters("N2/CH4", 0.2)
    @test_throws DomainError evaluate_state(0.0, 1e5, p.x, p.m, p.sigma,
                                            p.epsilon, p.mass, p.kij, "stable")
    @test_throws DomainError evaluate_state(298.15, -1.0, p.x, p.m, p.sigma,
                                            p.epsilon, p.mass, p.kij, "stable")
    @test_throws ArgumentError evaluate_state(298.15, 1e5, p.x, p.m, p.sigma,
                                              p.epsilon, p.mass, p.kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(298.15, 100.0, [0.2, 0.7],
                                                 p.m, p.sigma, p.epsilon, p.kij)
    @test_throws ArgumentError evaluate_pressure(298.15, 100.0, [-0.1, 1.1],
                                                 p.m, p.sigma, p.epsilon, p.kij)
    @test_throws ArgumentError evaluate_pressure(298.15, 100.0, p.x,
                                                 [1.0], p.sigma, p.epsilon, p.kij)
    @test_throws DomainError evaluate_pressure(298.15, -1.0, p.x, p.m,
                                               p.sigma, p.epsilon, p.kij)
    @test_throws DomainError evaluate_pressure(298.15, 1e10, p.x, p.m,
                                               p.sigma, p.epsilon, p.kij)
    asymmetric = [0.0 0.03; 0.02 0.0]
    @test_throws ArgumentError evaluate_pressure(298.15, 100.0, p.x, p.m,
                                                 p.sigma, p.epsilon, asymmetric)
    diagonal = [0.01 0.03; 0.03 0.0]
    @test_throws ArgumentError evaluate_pressure(298.15, 100.0, p.x, p.m,
                                                 p.sigma, p.epsilon, diagonal)
end