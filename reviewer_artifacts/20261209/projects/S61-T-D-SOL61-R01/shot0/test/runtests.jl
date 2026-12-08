using Test
using PCSAFT

const PARAMETERS = Dict(
    "N2" => (mass=28.0134, m=1.2414, sigma=3.2992, energy=89.223),
    "CH4" => (mass=16.0425, m=1.0000, sigma=3.7039, energy=150.030),
    "propane" => (mass=44.0956, m=2.0020, sigma=3.6184, energy=208.110),
    "n-hexane" => (mass=86.1754, m=3.0576, sigma=3.7983, energy=236.770),
)

function fixture(names)
    p = [PARAMETERS[name] for name in names]
    n = length(p)
    k = zeros(n, n)
    if n == 2 && Set(names) == Set(["N2", "CH4"])
        k[1, 2] = k[2, 1] = 0.03
    end
    (m=[v.m for v in p], sigma=[v.sigma for v in p],
     energy=[v.energy for v in p], mass=[v.mass for v in p], kij=k)
end

@testset "Supplied rounded public reference" begin
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))
    @test length(rows) == 21
    for line in rows[2:end]
        cols = split(line, ','; keepempty=true)
        id = String(cols[1])
        names = isempty(cols[3]) ? [String(cols[2])] :
                                  [String(cols[2]), String(cols[3])]
        v = fixture(names)
        T = parse(Float64, cols[4])
        P = parse(Float64, cols[5])
        x1 = parse(Float64, cols[6])
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        expected = parse.(Float64, cols[7:11])
        @testset "$id" begin
            s = evaluate_state(T, P, x, v.m, v.sigma, v.energy,
                               v.mass, v.kij, "stable")
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, expected[1]; rtol=2.0e-3, atol=0.02)
                @test isapprox(s.Z, expected[2]; rtol=0.0, atol=2.0e-4)
                @test isapprox(s.Ares_J_mol, expected[3]; rtol=3.0e-3, atol=0.03)
                @test isapprox(s.Hres_J_mol, expected[4]; rtol=3.0e-3, atol=0.1)
                @test isapprox(s.Sres_J_mol_K, expected[5]; rtol=3.0e-3, atol=0.004)
                p = evaluate_pressure(T, s.rho_mol_m3, x,
                                      v.m, v.sigma, v.energy, v.kij)
                @test p.converged
                @test isapprox(p.P_Pa, P; rtol=1.0e-8, atol=1.0e-5)
                @test isapprox(s.rho_kg_m3,
                               s.rho_mol_m3 * sum(x .* v.mass) / 1000.0;
                               rtol=1.0e-12)
            end
        end
    end
end

@testset "Limits and parameterization" begin
    v = fixture(["CH4"])
    zero_state = evaluate_pressure(300.0, 0.0, [1.0],
                                   v.m, v.sigma, v.energy, v.kij)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_pressure(300.0, 1.0e-5, [1.0],
                              v.m, v.sigma, v.energy, v.kij)
    @test dilute.converged
    @test abs(dilute.Z - 1.0) < 1.0e-7
    @test abs(dilute.Ares_J_mol) < 1.0e-3

    custom = evaluate_state(320.0, 2.0e6, [0.37, 0.63],
                            [1.17, 2.43], [3.12, 3.91], [103.7, 217.4],
                            [21.5, 55.8], [0.0 -0.015; -0.015 0.0], "stable")
    @test custom.converged
end

@testset "Permutation and thermodynamic identities" begin
    v = fixture(["N2", "CH4"])
    T = 298.15
    P = 8.0e6
    x = [0.25, 0.75]
    s = evaluate_state(T, P, x, v.m, v.sigma, v.energy,
                       v.mass, v.kij, "stable")
    r = [2, 1]
    swapped = evaluate_state(T, P, x[r], v.m[r], v.sigma[r], v.energy[r],
                             v.mass[r], v.kij[r, r], "stable")
    @test s.converged && swapped.converged
    if s.converged && swapped.converged
        @test isapprox(s.rho_mol_m3, swapped.rho_mol_m3; rtol=1.0e-10)
        @test isapprox(s.Ares_J_mol, swapped.Ares_J_mol; rtol=1.0e-10)
        @test isapprox(s.Hres_J_mol, swapped.Hres_J_mol; rtol=1.0e-10)
        @test isapprox(s.lnphi[r], swapped.lnphi; rtol=1.0e-9, atol=1.0e-10)
        @test isapprox(sum(x .* s.lnphi),
                       s.Ares_J_mol / (R * T) + s.Z - 1.0 - log(s.Z);
                       atol=1.0e-10)
        @test isapprox(s.Sres_J_mol_K,
                       (s.Hres_J_mol - s.Ares_J_mol) / T - R * (s.Z - 1.0);
                       atol=1.0e-10)
        @test isapprox(s.Sres_PT_J_mol_K,
                       s.Sres_J_mol_K + R * log(s.Z); atol=1.0e-12)

        rho = s.rho_mol_m3
        dr = rho * 1.0e-5
        am = evaluate_pressure(T, rho - dr, x, v.m, v.sigma, v.energy, v.kij)
        ap = evaluate_pressure(T, rho + dr, x, v.m, v.sigma, v.energy, v.kij)
        zfd = 1.0 + rho * (ap.Ares_J_mol - am.Ares_J_mol) / (2.0 * dr * R * T)
        @test isapprox(zfd, s.Z; rtol=2.0e-6, atol=2.0e-7)

        dt = T * 1.0e-5
        tm = evaluate_pressure(T - dt, rho, x, v.m, v.sigma, v.energy, v.kij)
        tp = evaluate_pressure(T + dt, rho, x, v.m, v.sigma, v.energy, v.kij)
        dadt = (tp.Ares_J_mol - tm.Ares_J_mol) / (2.0 * dt)
        @test isapprox(-dadt, s.Sres_J_mol_K; rtol=2.0e-6, atol=2.0e-6)
        hfd = s.Ares_J_mol - T * dadt + R * T * (s.Z - 1.0)
        @test isapprox(hfd, s.Hres_J_mol; rtol=2.0e-6, atol=2.0e-4)

        # Independently vary component mole numbers at fixed total volume.
        volume = 1.0 / rho
        step = 1.0e-6
        for i in 1:2
            nm = copy(x)
            np = copy(x)
            nm[i] -= step
            np[i] += step
            ntm = sum(nm)
            ntp = sum(np)
            pm = evaluate_pressure(T, ntm / volume, nm ./ ntm,
                                   v.m, v.sigma, v.energy, v.kij)
            pp = evaluate_pressure(T, ntp / volume, np ./ ntp,
                                   v.m, v.sigma, v.energy, v.kij)
            mufd = (ntp * pp.Ares_J_mol - ntm * pm.Ares_J_mol) /
                   (2.0 * step * R * T)
            @test isapprox(mufd, s.mu_res_over_RT[i]; rtol=3.0e-6, atol=3.0e-6)
        end
    end
end

@testset "Cryogenic phase selection" begin
    v = fixture(["N2", "CH4"])
    x = [0.2, 0.8]
    T = 90.0
    P = 1.5e5
    liquid = evaluate_state(T, P, x, v.m, v.sigma, v.energy,
                            v.mass, v.kij, "liquid")
    vapor = evaluate_state(T, P, x, v.m, v.sigma, v.energy,
                           v.mass, v.kij, "vapor")
    stable = evaluate_state(T, P, x, v.m, v.sigma, v.energy,
                            v.mass, v.kij, "stable")
    @test liquid.converged && vapor.converged && stable.converged
    if liquid.converged && vapor.converged && stable.converged
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
        gl = sum(x .* liquid.lnphi)
        gv = sum(x .* vapor.lnphi)
        @test sum(x .* stable.lnphi) <= min(gl, gv) + 1.0e-8
    end
end

@testset "Binary bubble and pure endpoint" begin
    v = fixture(["N2", "CH4"])
    T = 110.0
    x = [0.2, 0.8]
    b = bubble_point(T, x, v.m, v.sigma, v.energy, v.mass, v.kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-12)
        @test b.y_vapor[1] > x[1]
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        sl = evaluate_state(T, b.P_Pa, x, v.m, v.sigma, v.energy,
                            v.mass, v.kij, "liquid")
        sv = evaluate_state(T, b.P_Pa, b.y_vapor, v.m, v.sigma, v.energy,
                            v.mass, v.kij, "vapor")
        @test sl.converged && sv.converged
        if sl.converged && sv.converged
            residual = log.(x) .+ sl.lnphi .- log.(b.y_vapor) .- sv.lnphi
            @test maximum(abs.(residual)) < 1.0e-6
        end
    end

    endpoint = bubble_point(T, [0.0, 1.0], v.m, v.sigma, v.energy, v.mass, v.kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        sl = evaluate_state(T, endpoint.P_Pa, [0.0, 1.0],
                            v.m, v.sigma, v.energy, v.mass, v.kij, "liquid")
        sv = evaluate_state(T, endpoint.P_Pa, [0.0, 1.0],
                            v.m, v.sigma, v.energy, v.mass, v.kij, "vapor")
        @test sl.converged && sv.converged
        if sl.converged && sv.converged
            @test abs(sl.lnphi[2] - sv.lnphi[2]) < 1.0e-6
        end
    end
end

@testset "Validation and reported failures" begin
    v = fixture(["N2", "CH4"])
    x = [0.2, 0.8]
    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e5, x, v.m, v.sigma, v.energy, v.mass, v.kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, x, v.m, v.sigma, v.energy, v.mass, v.kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [0.2, 0.7], v.m, v.sigma, v.energy,
        v.mass, v.kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [-0.2, 1.2], v.m, v.sigma, v.energy,
        v.mass, v.kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, x, v.m, v.sigma, v.energy,
        v.mass, [0.0 0.03; 0.04 0.0], "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, x, v.m, v.sigma, v.energy,
        v.mass, v.kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, x, [1.0], v.sigma, v.energy, v.kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, x, v.m, v.sigma, v.energy, v.kij)
    @test_throws DomainError evaluate_pressure(
        300.0, 1.0e9, x, v.m, v.sigma, v.energy, v.kij)
    failed = evaluate_state(300.0, 1.0e100, x, v.m, v.sigma, v.energy,
                            v.mass, v.kij, "stable")
    @test !failed.converged
    @test isnan(failed.rho_mol_m3)
    @test !isempty(failed.message)
end