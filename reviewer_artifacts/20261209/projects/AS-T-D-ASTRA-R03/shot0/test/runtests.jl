using Test
using PCSAFT

const RGAS = 8.31446261815324

# Supplied validation fixtures, never used by the implementation.
const COMPONENTS = Dict(
    "N2" => (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    "CH4" => (mass=16.0425, m=1.0, sigma=3.7039, epsilon=150.030),
    "propane" => (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    "n-hexane" => (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
)

function fixture(names, interaction=0.0)
    c = [COMPONENTS[s] for s in names]
    n = length(c)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return (m=[v.m for v in c], sigma=[v.sigma for v in c],
            epsilon=[v.epsilon for v in c], mass=[v.mass for v in c], kij=k)
end

function state(T, P, x, f, phase="stable")
    evaluate_state(T, P, x, f.m, f.sigma, f.epsilon, f.mass, f.kij, phase)
end

function pressure(T, rho, x, f)
    evaluate_pressure(T, rho, x, f.m, f.sigma, f.epsilon, f.kij)
end

@testset "Public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        row = split(line, ','; keepempty=true)
        @testset "$(row[1])" begin
            T = parse(Float64, row[2])
            P = parse(Float64, row[3])
            x1 = parse(Float64, row[4])
            names = isempty(row[6]) ? [String(row[5])] :
                    [String(row[5]), String(row[6])]
            f = fixture(names, parse(Float64, row[7]))
            x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
            reference = parse.(Float64, row[8:12])
            s = state(T, P, x, f)
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, reference[1]; rtol=5e-4, atol=0.03)
                @test isapprox(s.Z, reference[2]; rtol=2e-4, atol=8e-5)
                @test isapprox(s.Ares_J_mol, reference[3]; rtol=5e-4, atol=0.015)
                @test isapprox(s.Hres_J_mol, reference[4]; rtol=8e-4, atol=0.15)
                @test isapprox(s.Sres_J_mol_K, reference[5]; rtol=2e-3, atol=0.002)
                p = pressure(T, s.rho_mol_m3, x, f)
                @test p.converged
                @test isapprox(p.P_Pa, P; rtol=3e-9, atol=1e-6)
                @test isapprox(p.Z, s.Z; rtol=1e-12)
                @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol=1e-12)
                @test isapprox(s.Z * RGAS * T * s.rho_mol_m3, P; rtol=3e-9)
            end
        end
    end
end

@testset "Thermodynamic identities" begin
    f = fixture(["N2", "CH4"], 0.03)
    x = [0.4, 0.6]
    T = 298.15
    s = state(T, 2e6, x, f)
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        hr = rho * 1e-4
        lo = pressure(T, rho - hr, x, f)
        hi = pressure(T, rho + hr, x, f)
        zfd = 1.0 + rho / (RGAS * T) *
              (hi.Ares_J_mol - lo.Ares_J_mol) / (2.0 * hr)
        @test isapprox(zfd, s.Z; rtol=2e-7, atol=2e-8)

        ht = T * 1e-4
        tlo = pressure(T - ht, rho, x, f)
        thi = pressure(T + ht, rho, x, f)
        at = (thi.Ares_J_mol - tlo.Ares_J_mol) / (2.0 * ht)
        hfd = s.Ares_J_mol - T * at + RGAS * T * (s.Z - 1.0)
        @test isapprox(hfd, s.Hres_J_mol; rtol=3e-7, atol=2e-5)
        @test isapprox(-at, s.Sres_J_mol_K; rtol=3e-7, atol=2e-7)
        @test isapprox(s.Sres_PT_J_mol_K,
                       s.Sres_J_mol_K + RGAS * log(s.Z); atol=1e-12)

        # Differentiate extensive residual Helmholtz energy at fixed T,V.
        volume = 1.0 / rho
        hn = 1e-5
        for k in 1:2
            np = copy(x)
            nm = copy(x)
            np[k] += hn
            nm[k] -= hn
            ntp = sum(np)
            ntm = sum(nm)
            ap = ntp * pressure(T, ntp / volume, np / ntp, f).Ares_J_mol
            am = ntm * pressure(T, ntm / volume, nm / ntm, f).Ares_J_mol
            mufd = (ap - am) / (2.0 * hn * RGAS * T)
            @test isapprox(mufd, s.lnphi[k] + log(s.Z);
                           rtol=2e-6, atol=2e-7)
        end

        perm = [2, 1]
        other = evaluate_state(T, 2e6, x[perm], f.m[perm], f.sigma[perm],
                               f.epsilon[perm], f.mass[perm],
                               f.kij[perm, perm], "stable")
        @test other.converged
        @test isapprox(other.rho_mol_m3, s.rho_mol_m3; rtol=1e-9)
        @test isapprox(other.Hres_J_mol, s.Hres_J_mol; rtol=1e-9)
        @test isapprox(other.lnphi, s.lnphi[perm]; rtol=1e-8, atol=1e-10)
    end
end

@testset "Ideal-gas limit and validation" begin
    f = fixture(["CH4"])
    p0 = pressure(300.0, 0.0, [1.0], f)
    @test p0.converged
    @test p0.P_Pa == 0.0
    @test p0.Z == 1.0
    @test p0.Ares_J_mol == 0.0
    p = pressure(300.0, 1e-7, [1.0], f)
    @test isapprox(p.Z, 1.0; atol=1e-9)
    @test isapprox(p.P_Pa, RGAS * 300.0 * 1e-7; rtol=1e-9)
    @test abs(p.Ares_J_mol) < 1e-6
    @test_throws ArgumentError state(0.0, 1e5, [1.0], f)
    @test_throws ArgumentError state(300.0, 0.0, [1.0], f)
    @test_throws ArgumentError state(300.0, 1e5, [0.9], f)
    @test_throws ArgumentError state(300.0, 1e5, [1.0], f, "unknown")
    @test_throws ArgumentError pressure(300.0, -1.0, [1.0], f)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5, 0.5], [1.0], [3.7], [150.0], zeros(2, 2))
    f2 = fixture(["N2", "CH4"], 0.03)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5, 0.5], f2.m, f2.sigma, f2.epsilon,
        [0.0 0.02; 0.03 0.0])
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [-0.1, 1.1], f2.m, f2.sigma, f2.epsilon, f2.kij)
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], f.m, f.sigma, f.epsilon, [-16.0], f.kij, "stable")
end

@testset "Titan liquid and vapor branches" begin
    f = fixture(["N2", "CH4"], 0.03)
    x = [0.2, 0.8]
    l = state(90.0, 150000.0, x, f, "liquid")
    v = state(90.0, 150000.0, x, f, "vapor")
    @test l.converged
    @test v.converged
    if l.converged && v.converged
        @test l.rho_mol_m3 > v.rho_mol_m3
        @test isapprox(pressure(90.0, l.rho_mol_m3, x, f).P_Pa,
                       150000.0; rtol=3e-9)
        @test isapprox(pressure(90.0, v.rho_mol_m3, x, f).P_Pa,
                       150000.0; rtol=3e-9)
    end
end

@testset "Bubble equilibrium" begin
    f = fixture(["N2", "CH4"], 0.03)
    x = [0.2, 0.8]
    b = bubble_point(110.0, x, f.m, f.sigma, f.epsilon, f.mass, f.kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test all(t -> 0.0 < t < 1.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = state(110.0, b.P_Pa, x, f, "liquid")
        v = state(110.0, b.P_Pa, b.y_vapor, f, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            @test maximum(abs.(log.(x) .+ l.lnphi .-
                               log.(b.y_vapor) .- v.lnphi)) < 2e-7
            @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
            @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
        end
    end
    endpoint = bubble_point(110.0, [0.0, 1.0], f.m, f.sigma,
                            f.epsilon, f.mass, f.kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end