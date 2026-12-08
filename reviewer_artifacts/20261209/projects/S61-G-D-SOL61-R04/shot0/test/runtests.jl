using Test
using PCSAFT

const PARAMETERS = Dict(
    "N2" => (1.2414, 3.2992, 89.223, 28.0134),
    "CH4" => (1.0000, 3.7039, 150.030, 16.0425),
    "propane" => (2.0020, 3.6184, 208.110, 44.0956),
    "n-hexane" => (3.0576, 3.7983, 236.770, 86.1754),
)

@testset "Supplied public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_states.csv"))
    for line in lines[2:end]
        isempty(strip(line)) && continue
        f = split(line, ','; keepempty = true)
        id, c1, c2 = f[1], f[2], f[3]
        vals = parse.(Float64, f[4:end])
        T, P, x1, interaction, rho, rhomass, Z, A, H, S = vals
        names = isempty(c2) ? [c1] : [c1, c2]
        pars = [PARAMETERS[name] for name in names]
        m = [p[1] for p in pars]
        sigma = [p[2] for p in pars]
        epsilon = [p[3] for p in pars]
        mass = [p[4] for p in pars]
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(length(names), length(names))
        if length(names) == 2
            kij[1, 2] = kij[2, 1] = interaction
        end
        @testset "$id" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, rho; rtol = 3e-4, atol = 0.03)
                @test isapprox(s.rho_mass_kg_m3, rhomass; rtol = 6e-4, atol = 0.011)
                @test isapprox(s.Z, Z; rtol = 3e-4, atol = 1.5e-4)
                @test isapprox(s.Ares_J_mol, A; rtol = 2e-3, atol = 0.25)
                @test isapprox(s.Hres_J_mol, H; rtol = 2e-3, atol = 0.25)
                @test isapprox(s.Sres_J_mol_K, S; rtol = 2e-3, atol = 0.001)
                p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test p.converged
                @test isapprox(p.P_Pa, P; rtol = 1e-8)
                @test isapprox(p.Z, s.Z; rtol = 1e-10)
                @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol = 1e-10, atol = 1e-8)
            end
        end
    end
end

@testset "Limits and input validation" begin
    m, sigma, epsilon, mass, kij = [1.0], [3.7039], [150.03], [16.0425], zeros(1, 1)
    p0 = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, kij)
    @test p0.converged
    @test p0.P_Pa == 0.0
    @test p0.Z == 1.0
    @test p0.Ares_J_mol == 0.0
    dilute = evaluate_state(300.0, 1.0, [1.0], m, sigma, epsilon, mass, kij, "vapor")
    @test dilute.converged
    if dilute.converged
        @test isapprox(dilute.Z, 1.0; atol = 1e-6)
        @test maximum(abs, dilute.lnphi) < 1e-6
        @test isapprox(dilute.rho_mol_m3, 1.0 / (PCSAFT.R * 300.0); rtol = 1e-6)
    end
    @test_throws ArgumentError evaluate_state(0.0, 1e5, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.9], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [1.0], [0.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5, 0.5],
        [1.0, 2.0], [3.7, 3.6], [150.0, 208.0], [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [1.0], m, sigma, epsilon, ones(1, 1))
    @test_throws DomainError evaluate_pressure(300.0, 1e9, [1.0], m, sigma, epsilon, kij)
end

@testset "Thermodynamic identities and permutation" begin
    T, P = 320.0, 4e6
    x = [0.3, 0.7]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    kij = [0.0 0.01; 0.01 0.0]
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    @test s.converged
    if s.converged
        Gphi = PCSAFT.R * T * sum(x .* s.lnphi)
        @test isapprox(Gphi, s.Gres_J_mol; rtol = 1e-10, atol = 1e-7)
        @test isapprox(s.Hres_J_mol - T * s.Sres_P_J_mol_K,
                       s.Gres_J_mol; rtol = 1e-10, atol = 1e-7)
        @test isapprox(s.Sres_P_J_mol_K - s.Sres_J_mol_K,
                       PCSAFT.R * log(s.Z); atol = 1e-10)
        @test isapprox(s.Gres_J_mol,
                       s.Ares_J_mol + PCSAFT.R * T * (s.Z - 1.0 - log(s.Z));
                       atol = 1e-8)

        rho = s.rho_mol_m3
        drho = rho * 2e-5
        ap = evaluate_pressure(T, rho + drho, x, m, sigma, epsilon, kij).Ares_J_mol
        am = evaluate_pressure(T, rho - drho, x, m, sigma, epsilon, kij).Ares_J_mol
        derivative = (ap - am) / (2.0 * drho)
        @test isapprox(1.0 + rho * derivative / (PCSAFT.R * T), s.Z;
                       rtol = 2e-6, atol = 1e-7)

        dt = 0.002
        aplus = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol /
                (PCSAFT.R * (T + dt))
        aminus = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol /
                 (PCSAFT.R * (T - dt))
        daT = (aplus - aminus) / (2.0 * dt)
        Hfd = PCSAFT.R * T * (-T * daT + s.Z - 1.0)
        @test isapprox(Hfd, s.Hres_J_mol; rtol = 2e-6, atol = 0.002)

        perm = [2, 1]
        reversed = evaluate_state(T, P, x[perm], m[perm], sigma[perm],
                                  epsilon[perm], mass[perm], kij[perm, perm], "stable")
        @test reversed.converged
        if reversed.converged
            @test isapprox(reversed.rho_mol_m3, s.rho_mol_m3; rtol = 1e-8)
            @test isapprox(reversed.Ares_J_mol, s.Ares_J_mol; rtol = 1e-8)
            @test isapprox(reversed.Hres_J_mol, s.Hres_J_mol; rtol = 1e-8)
            @test all(isapprox.(reversed.lnphi, s.lnphi[perm]; rtol = 1e-8, atol = 1e-8))
        end
    end

    pure = evaluate_state(300.0, 1e6, [1.0], [2.0020], [3.6184], [208.11],
                          [44.0956], zeros(1, 1), "stable")
    endpoint = evaluate_state(300.0, 1e6, [1.0, 0.0], m, sigma, epsilon, mass,
                              zeros(2, 2), "stable")
    @test pure.converged && endpoint.converged
    if pure.converged && endpoint.converged
        @test isapprox(pure.rho_mol_m3, endpoint.rho_mol_m3; rtol = 1e-9)
        @test isapprox(pure.lnphi[1], endpoint.lnphi[1]; atol = 1e-8)
        @test all(isfinite, endpoint.lnphi)
    end
end

@testset "Density branches and EOS saturation" begin
    T = 300.0
    m, sigma, epsilon, mass = [2.0020], [3.6184], [208.11], [44.0956]
    kij = zeros(1, 1)
    v = evaluate_state(T, 8e5, [1.0], m, sigma, epsilon, mass, kij, "vapor")
    l = evaluate_state(T, 8e5, [1.0], m, sigma, epsilon, mass, kij, "liquid")
    s = evaluate_state(T, 8e5, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test v.converged && l.converged && s.converged
    if v.converged && l.converged && s.converged
        @test l.rho_mol_m3 > v.rho_mol_m3
        @test isapprox(s.Gres_J_mol, min(v.Gres_J_mol, l.Gres_J_mol); atol = 1e-6)
    end
    sat = bubble_point(T, [1.0], m, sigma, epsilon, mass, kij)
    @test sat.converged
    if sat.converged
        @test sat.rho_liquid_mol_m3 > sat.rho_vapor_mol_m3
        v = evaluate_state(T, sat.P_Pa, [1.0], m, sigma, epsilon, mass, kij, "vapor")
        l = evaluate_state(T, sat.P_Pa, [1.0], m, sigma, epsilon, mass, kij, "liquid")
        @test v.converged && l.converged
        if v.converged && l.converged
            @test abs(v.lnphi[1] - l.lnphi[1]) < 1e-7
        end
    end
    supercritical = bubble_point(600.0, [1.0], m, sigma, epsilon, mass, kij)
    @test !supercritical.converged
end

@testset "Binary bubble and endpoint" begin
    T, x = 300.0, [0.5, 0.5]
    m, sigma = [2.0020, 3.0576], [3.6184, 3.7983]
    epsilon, mass = [208.11, 236.77], [44.0956, 86.1754]
    kij = zeros(2, 2)
    b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol = 1e-14)
        @test all(v -> v > 0.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, kij, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            residual = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
            @test maximum(abs, residual) < 1e-7
            pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x, m, sigma, epsilon, kij)
            pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor, m, sigma, epsilon, kij)
            @test isapprox(pl.P_Pa, b.P_Pa; rtol = 1e-8)
            @test isapprox(pv.P_Pa, b.P_Pa; rtol = 1e-8)
        end
    end
    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, mass, kij)
    pure = bubble_point(T, [1.0], m[1:1], sigma[1:1], epsilon[1:1], mass[1:1], zeros(1, 1))
    @test endpoint.converged && pure.converged
    if endpoint.converged && pure.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test isapprox(endpoint.P_Pa, pure.P_Pa; rtol = 1e-9)
    end
end