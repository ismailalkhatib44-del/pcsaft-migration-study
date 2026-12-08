using Test
using PCSAFT

const RGAS = PCSAFT.R

# Parameters and names are validation fixtures only. The implementation
# accepts explicit parameter vectors and contains no component database.
const PARAMETERS = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

@testset "Frozen public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        isempty(strip(line)) && continue
        row = split(line, ',')
        id = String(row[1])
        T = parse(Float64, row[2])
        P = parse(Float64, row[3])
        x1 = parse(Float64, row[4])
        names = row[6] == "-" ? [String(row[5])] : [String(row[5]), String(row[6])]
        par = [PARAMETERS[name] for name in names]
        m = [z.m for z in par]
        sigma = [z.sigma for z in par]
        epsilon = [z.epsilon for z in par]
        mass = [z.mass for z in par]
        x = length(par) == 1 ? [1.0] : [x1, 1.0 - x1]
        k = parse(Float64, row[7])
        kij = zeros(length(par), length(par))
        if length(par) == 2
            kij[1, 2] = k
            kij[2, 1] = k
        end
        ref = parse.(Float64, row[8:13])
        @testset "$id" begin
            s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, ref[1]; rtol=5.0e-4, atol=0.02)
                @test isapprox(s.rho_mass_kg_m3, ref[2]; rtol=5.0e-4, atol=0.01)
                @test isapprox(s.Z, ref[3]; rtol=0.0, atol=1.5e-4)
                @test isapprox(s.Ares_J_mol, ref[4]; rtol=1.0e-3, atol=0.03)
                @test isapprox(s.Hres_J_mol, ref[5]; rtol=1.0e-3, atol=0.1)
                @test isapprox(s.Sres_J_mol_K, ref[6]; rtol=3.0e-3, atol=0.001)
                back = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test back.converged
                @test isapprox(back.P_Pa, P; rtol=2.0e-8)
                @test isapprox(back.Z, s.Z; rtol=2.0e-11)
                @test isapprox(
                    s.Gres_J_mol,
                    s.Hres_J_mol - T * s.Sres_P_J_mol_K;
                    rtol=2.0e-11, atol=1.0e-8
                )
                @test isapprox(
                    sum(x .* s.lnphi),
                    s.Gres_J_mol / (RGAS * T);
                    rtol=2.0e-10, atol=1.0e-11
                )
            end
        end
    end
end

@testset "Zero density, dilute limit, and validation" begin
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    x = [1.0]
    kij = zeros(1, 1)
    z = evaluate_pressure(400.0, 0.0, x, m, sigma, epsilon, kij)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
    low = evaluate_pressure(400.0, 1.0e-8, x, m, sigma, epsilon, kij)
    @test low.converged
    @test isapprox(low.Z, 1.0; atol=1.0e-10)
    @test isapprox(low.P_Pa, 1.0e-8 * RGAS * 400.0; rtol=1.0e-10)

    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e5, x, m, sigma, epsilon, mass, kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, x, m, sigma, epsilon, mass, kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [0.5], m, sigma, epsilon, mass, kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, x, m, sigma, epsilon, mass, kij, "unknown"
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, x, m, sigma, epsilon, kij
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 2.0],
        [3.7, 3.6], [150.0, 208.0], [0.0 0.02; 0.01 0.0]
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], [1.0], [3.7], [150.0], zeros(2, 2)
    )
end

@testset "Independent finite-difference identities" begin
    T = 500.0
    rho = 1500.0
    x = [0.35, 0.65]
    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    kij = [0.0 0.017; 0.017 0.0]

    p0 = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    @test p0.converged
    dr = 0.02
    ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, kij).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, kij).Ares_J_mol
    Zfd = 1.0 + rho * (ap - am) / (2.0 * dr * RGAS * T)
    @test isapprox(p0.Z, Zfd; rtol=2.0e-7, atol=2.0e-8)

    state = evaluate_state(T, p0.P_Pa, x, m, sigma, epsilon, mass, kij, "stable")
    @test state.converged
    if state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=1.0e-8)
        dt = 0.005
        atp = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol /
              (RGAS * (T + dt))
        atm = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, kij).Ares_J_mol /
              (RGAS * (T - dt))
        at = (atp - atm) / (2.0 * dt)
        Hfd = RGAS * T * (-T * at + p0.Z - 1.0)
        @test isapprox(state.Hres_J_mol, Hfd; rtol=2.0e-7, atol=1.0e-5)

        # Differentiate total Ares with respect to component mole amount
        # at fixed temperature and volume. Both density and composition
        # therefore change. This independently checks the fugacity formula.
        dn = 1.0e-5
        volume = 1.0 / rho
        for i in 1:2
            np = copy(x)
            nm = copy(x)
            np[i] += dn
            nm[i] -= dn
            ntp = sum(np)
            ntm = sum(nm)
            pp = evaluate_pressure(
                T, ntp / volume, np ./ ntp, m, sigma, epsilon, kij
            )
            pm = evaluate_pressure(
                T, ntm / volume, nm ./ ntm, m, sigma, epsilon, kij
            )
            mur = (ntp * pp.Ares_J_mol - ntm * pm.Ares_J_mol) /
                  (2.0 * dn * RGAS * T)
            @test isapprox(state.lnphi[i], mur - log(state.Z); atol=2.0e-7)
        end

        perm = [2, 1]
        swapped = evaluate_state(
            T, p0.P_Pa, x[perm], m[perm], sigma[perm],
            epsilon[perm], mass[perm], kij[perm, perm], "stable"
        )
        @test swapped.converged
        if swapped.converged
            @test isapprox(swapped.rho_mol_m3, state.rho_mol_m3; rtol=1.0e-9)
            @test isapprox(swapped.lnphi, state.lnphi[perm]; rtol=1.0e-8, atol=1.0e-10)
        end
    end

    endpoint = evaluate_pressure(
        T, 500.0, [1.0, 0.0], m, sigma, epsilon, kij
    )
    pure = evaluate_pressure(
        T, 500.0, [1.0], m[1:1], sigma[1:1], epsilon[1:1], zeros(1, 1)
    )
    @test isapprox(endpoint.P_Pa, pure.P_Pa; rtol=1.0e-12)
    @test isapprox(endpoint.Ares_J_mol, pure.Ares_J_mol; rtol=1.0e-12)
end

@testset "Binary bubble and pure endpoint" begin
    T = 330.0
    x = [0.5, 0.5]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=2.0e-15)
        @test all(z -> z > 0.0, b.y_vapor)
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(
            T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, kij, "vapor"
        )
        @test l.converged && v.converged
        if l.converged && v.converged
            f = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
            @test maximum(abs.(f)) < 1.0e-7
            @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-8)
            @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-8)
        end
    end

    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        l = evaluate_state(
            T, endpoint.P_Pa, [1.0], m[1:1], sigma[1:1],
            epsilon[1:1], mass[1:1], zeros(1, 1), "liquid"
        )
        v = evaluate_state(
            T, endpoint.P_Pa, [1.0], m[1:1], sigma[1:1],
            epsilon[1:1], mass[1:1], zeros(1, 1), "vapor"
        )
        @test l.converged && v.converged
        if l.converged && v.converged
            @test l.rho_mol_m3 > v.rho_mol_m3
            @test abs(l.lnphi[1] - v.lnphi[1]) < 1.0e-7
        end
    end
end