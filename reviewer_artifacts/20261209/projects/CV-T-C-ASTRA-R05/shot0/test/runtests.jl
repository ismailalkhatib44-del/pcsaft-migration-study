using Test
using TitanPCSAFT

const SEGMENTS = [1.2414, 1.0, 2.0020, 3.0576]
const DIAMETERS = [3.2992, 3.7039, 3.6184, 3.7983]
const ENERGIES = [89.223, 150.030, 208.110, 236.770]
const MASSES = [28.0134, 16.0425, 44.0956, 86.1754]

@testset "Supplied rounded public reference states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in lines[2:end]
        fields = split(line, ',')
        identifier = fields[1]
        T, P, x1 = parse.(Float64, fields[2:4])
        i, j = parse.(Int, fields[5:6])
        interaction = parse(Float64, fields[7])
        rho_ref, z_ref, a_ref, h_ref, s_ref = parse.(Float64, fields[8:12])
        indices = j == 0 ? [i] : [i, j]
        composition = j == 0 ? [1.0] : [x1, 1 - x1]
        kij = j == 0 ? zeros(1, 1) : [0.0 interaction; interaction 0.0]
        m, sig, eng, mass = SEGMENTS[indices], DIAMETERS[indices],
                            ENERGIES[indices], MASSES[indices]
        @testset "$identifier" begin
            state = evaluate_state(T, P, composition, m, sig, eng, mass, kij, "stable")
            @test state.converged
            if state.converged
                @test isapprox(state.rho_mol_m3, rho_ref; rtol=0.002, atol=0.02)
                @test isapprox(state.Z, z_ref; rtol=0.002, atol=0.0001)
                @test isapprox(state.Ares_J_mol, a_ref; rtol=0.003, atol=0.1)
                @test isapprox(state.Hres_J_mol, h_ref; rtol=0.003, atol=0.2)
                @test isapprox(state.Sres_J_mol_K, s_ref; rtol=0.004, atol=0.003)
                pressure = evaluate_pressure(T, state.rho_mol_m3,
                                             composition, m, sig, eng, kij)
                @test pressure.converged
                @test isapprox(pressure.P_Pa, P; rtol=1e-8, atol=2e-5)
                @test isapprox(state.Gres_J_mol,
                               state.Hres_J_mol - T * state.Sres_TP_J_mol_K;
                               rtol=1e-11, atol=1e-9)
                @test isapprox(sum(composition .* state.lnphi),
                               state.Gres_J_mol / (R * T);
                               rtol=1e-10, atol=1e-11)
            end
        end
    end
end

@testset "Independent Helmholtz derivatives and limiting behavior" begin
    x = [0.37, 0.63]
    m = SEGMENTS[1:2]
    sig = DIAMETERS[1:2]
    eng = ENERGIES[1:2]
    mass = MASSES[1:2]
    kij = [0.0 0.03; 0.03 0.0]
    T = 280.0
    rho = 3500.0
    q = evaluate_pressure(T, rho, x, m, sig, eng, kij)

    drho = rho * 1e-5
    am = evaluate_pressure(T, rho - drho, x, m, sig, eng, kij).Ares_J_mol
    ap = evaluate_pressure(T, rho + drho, x, m, sig, eng, kij).Ares_J_mol
    @test isapprox(q.Z, 1 + rho * (ap - am) / (2 * drho * R * T);
                   rtol=1e-8, atol=1e-9)

    state = evaluate_state(T, q.P_Pa, x, m, sig, eng, mass, kij, "stable")
    @test state.converged
    dT = 0.002
    am = evaluate_pressure(T - dT, rho, x, m, sig, eng, kij).Ares_J_mol
    ap = evaluate_pressure(T + dT, rho, x, m, sig, eng, kij).Ares_J_mol
    entropy_rho = -(ap - am) / (2 * dT)
    @test isapprox(state.Sres_J_mol_K, entropy_rho; rtol=2e-7, atol=1e-7)
    @test isapprox(state.Hres_J_mol,
                   q.Ares_J_mol + T * entropy_rho + R * T * (q.Z - 1);
                   rtol=2e-7, atol=1e-5)

    # Differentiate total residual Helmholtz energy with respect to moles
    # at constant volume. This separately verifies composition constraints.
    amounts = copy(x)
    volume = 1 / rho
    function total_residual(n)
        ntotal = sum(n)
        result = evaluate_pressure(T, ntotal / volume, n / ntotal,
                                   m, sig, eng, kij)
        return ntotal * result.Ares_J_mol
    end
    dn = 1e-5
    for k in 1:2
        plus, minus = copy(amounts), copy(amounts)
        plus[k] += dn
        minus[k] -= dn
        mu_fd = (total_residual(plus) - total_residual(minus)) / (2 * dn * R * T)
        @test isapprox(state.mu_res_over_RT[k], mu_fd; rtol=2e-7, atol=1e-8)
    end

    perm = [2, 1]
    reversed = evaluate_state(T, q.P_Pa, x[perm], m[perm], sig[perm],
                              eng[perm], mass[perm], kij[perm, perm], "stable")
    @test reversed.converged
    @test isapprox(reversed.rho_mol_m3, state.rho_mol_m3; rtol=1e-10)
    @test isapprox(reversed.lnphi, state.lnphi[perm]; rtol=1e-9, atol=1e-10)

    zero = evaluate_pressure(T, 0.0, x, m, sig, eng, kij)
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0
    dilute = evaluate_state(T, 0.01, x, m, sig, eng, mass, kij, "vapor")
    @test dilute.converged
    @test abs(dilute.Z - 1) < 1e-7
    @test maximum(abs.(dilute.lnphi)) < 1e-7
end

@testset "Cryogenic density branches and binary coexistence" begin
    x = [0.2, 0.8]
    m, sig, eng, mass = SEGMENTS[1:2], DIAMETERS[1:2],
                        ENERGIES[1:2], MASSES[1:2]
    kij = [0.0 0.03; 0.03 0.0]
    liquid = evaluate_state(90.0, 150000.0, x, m, sig, eng, mass, kij, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, sig, eng, mass, kij, "vapor")
    @test liquid.converged
    @test vapor.converged
    @test liquid.rho_mol_m3 > 10 * vapor.rho_mol_m3

    bubble = bubble_point(110.0, x, m, sig, eng, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test all(v -> 0 <= v <= 1, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > 1.001 * bubble.rho_vapor_mol_m3
        l = evaluate_state(110.0, bubble.P_Pa, x, m, sig, eng, mass, kij, "liquid")
        v = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                           m, sig, eng, mass, kij, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) + l.lnphi -
                           log.(bubble.y_vapor) - v.lnphi)) < 1e-7
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sig, eng, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end

@testset "Input rejection" begin
    x = [1.0]
    m, sig, eng, mass = [1.0], [3.7039], [150.03], [16.0425]
    kij = zeros(1, 1)
    @test_throws ArgumentError evaluate_state(0.0, 1e5, x, m, sig, eng, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, x, m, sig, eng, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.5], m, sig, eng, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, sig, eng, mass, kij, "unknown")
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, x, [1.0, 2.0], sig, eng, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, sig, eng, kij)
    @test_throws DomainError evaluate_pressure(300.0, 1e8, x, m, sig, eng, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5, 0.5],
                                                [1.0, 1.0], [3.0, 3.0],
                                                [100.0, 100.0], [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, m, sig, eng,
                                                reshape([0.1], 1, 1))
end