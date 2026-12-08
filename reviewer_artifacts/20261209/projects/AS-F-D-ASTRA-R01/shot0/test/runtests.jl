using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

const RGAS = 8.31446261815324
const FIXTURE_M = [1.2414, 1.0000, 2.0020, 3.0576]
const FIXTURE_SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const FIXTURE_EPSILON = [89.223, 150.030, 208.110, 236.770]
const FIXTURE_MASS = [28.0134, 16.0425, 44.0956, 86.1754]

@testset "Frozen public reference rows" begin
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for line in rows[2:end]
        fields = split(line, ',')
        label = fields[1]
        T = parse(Float64, fields[2])
        P = parse(Float64, fields[3])
        x1 = parse(Float64, fields[4])
        i = parse(Int, fields[5])
        j = parse(Int, fields[6])
        kij_value = parse(Float64, fields[7])
        indices = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(length(indices), length(indices))
        if length(indices) == 2
            kij[1, 2] = kij_value
            kij[2, 1] = kij_value
        end
        mm = FIXTURE_M[indices]
        ss = FIXTURE_SIGMA[indices]
        ee = FIXTURE_EPSILON[indices]
        masses = FIXTURE_MASS[indices]
        expected = parse.(Float64, fields[8:12])

        @testset "$label" begin
            state = evaluate_state(T, P, x, mm, ss, ee, masses, kij, "stable")
            @test state.converged
            if state.converged
                # Reference rows are rounded and may use older constants.
                @test isapprox(state.rho_mol_m3, expected[1]; rtol=8e-4, atol=0.02)
                @test isapprox(state.Z, expected[2]; rtol=8e-4, atol=7e-5)
                @test isapprox(state.Ares_J_mol, expected[3]; rtol=1e-3, atol=0.1)
                @test isapprox(state.Hres_J_mol, expected[4]; rtol=1e-3, atol=0.15)
                @test isapprox(state.Sres_J_mol_K, expected[5]; rtol=2e-3, atol=0.004)
                pressure = evaluate_pressure(T, state.rho_mol_m3, x, mm, ss, ee, kij)
                @test pressure.converged
                @test isapprox(pressure.P_Pa, P; rtol=2e-8)
                @test isapprox(state.rho_mol_m3 * RGAS * T * state.Z, P; rtol=2e-8)
                @test isapprox(
                    sum(x .* state.lnphi),
                    state.Gres_J_mol / (RGAS * T);
                    atol=2e-11, rtol=2e-11
                )
                @test isapprox(
                    state.Hres_J_mol - T * state.Sres_TP_J_mol_K,
                    state.Gres_J_mol;
                    atol=2e-8, rtol=2e-11
                )
                @test isapprox(
                    state.Sres_TP_J_mol_K - state.Sres_J_mol_K,
                    RGAS * log(state.Z);
                    atol=2e-12
                )
            end
        end
    end
end

@testset "Ideal-gas limit and parameterized evaluation" begin
    mm = [0.85]
    ss = [3.4]
    ee = [130.0]
    kij = zeros(1, 1)
    zero_state = evaluate_pressure(350.0, 0.0, [1.0], mm, ss, ee, kij)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_pressure(350.0, 1.0e-5, [1.0], mm, ss, ee, kij)
    @test dilute.converged
    @test abs(dilute.Z - 1.0) < 1.0e-6
end

@testset "Derivative consistency and permutation" begin
    T = 310.0
    rho = 3500.0
    x = [0.35, 0.65]
    mm = FIXTURE_M[1:2]
    ss = FIXTURE_SIGMA[1:2]
    ee = FIXTURE_EPSILON[1:2]
    masses = FIXTURE_MASS[1:2]
    kij = [0.0 0.03; 0.03 0.0]
    base = evaluate_pressure(T, rho, x, mm, ss, ee, kij)
    @test base.converged
    state = evaluate_state(T, base.P_Pa, x, mm, ss, ee, masses, kij, "stable")
    @test state.converged

    h = 1.0e-5
    plus = evaluate_pressure(T, rho * (1.0 + h), x, mm, ss, ee, kij)
    minus = evaluate_pressure(T, rho * (1.0 - h), x, mm, ss, ee, kij)
    z_fd = 1.0 + (plus.Ares_J_mol - minus.Ares_J_mol) /
                     (2.0 * h * RGAS * T)
    @test isapprox(base.Z, z_fd; rtol=2e-7, atol=2e-8)

    dT = 0.01
    hot = evaluate_pressure(T + dT, rho, x, mm, ss, ee, kij)
    cold = evaluate_pressure(T - dT, rho, x, mm, ss, ee, kij)
    aT = (hot.Ares_J_mol / (RGAS * (T + dT)) -
          cold.Ares_J_mol / (RGAS * (T - dT))) / (2.0 * dT)
    h_fd = RGAS * T * (-T * aT + base.Z - 1.0)
    @test isapprox(state.Hres_J_mol, h_fd; rtol=2e-6, atol=2e-5)

    # Differentiate extensive residual Helmholtz energy with respect to
    # component mole number at fixed total volume. This independently
    # checks the unconstrained-composition chemical-potential calculation.
    for i in 1:2
        xp = copy(x)
        xm = copy(x)
        xp[i] += h
        xm[i] -= h
        xp ./= (1.0 + h)
        xm ./= (1.0 - h)
        ap = evaluate_pressure(T, rho * (1.0 + h), xp, mm, ss, ee, kij)
        am = evaluate_pressure(T, rho * (1.0 - h), xm, mm, ss, ee, kij)
        mu_fd = ((1.0 + h) * ap.Ares_J_mol -
                 (1.0 - h) * am.Ares_J_mol) / (2.0 * h * RGAS * T)
        @test isapprox(state.lnphi[i], mu_fd - log(base.Z);
                       rtol=2e-6, atol=2e-7)
    end

    order = [2, 1]
    swapped = evaluate_state(
        T, base.P_Pa, x[order], mm[order], ss[order], ee[order],
        masses[order], kij[order, order], "stable"
    )
    @test swapped.converged
    @test isapprox(swapped.rho_mol_m3, state.rho_mol_m3; rtol=1e-9)
    @test isapprox(swapped.Hres_J_mol, state.Hres_J_mol; rtol=1e-9)
    @test all(isapprox.(swapped.lnphi, state.lnphi[order]; rtol=1e-8, atol=1e-9))

    ghost = evaluate_state(
        300.0, 1.0e6, [1.0, 0.0], mm, ss, ee, masses, kij, "stable"
    )
    pure = evaluate_state(
        300.0, 1.0e6, [1.0], mm[1:1], ss[1:1], ee[1:1],
        masses[1:1], zeros(1, 1), "stable"
    )
    @test ghost.converged && pure.converged
    @test isapprox(ghost.rho_mol_m3, pure.rho_mol_m3; rtol=1e-9)
    @test isapprox(ghost.lnphi[1], pure.lnphi[1]; atol=1e-10)
end

@testset "Pure saturation and binary coexistence" begin
    methane = bubble_point(
        150.0, [1.0], [1.0], [3.7039], [150.03], [16.0425], zeros(1, 1)
    )
    @test methane.converged
    if methane.converged
        @test methane.rho_liquid_mol_m3 > methane.rho_vapor_mol_m3
        sl = evaluate_state(
            150.0, methane.P_Pa, [1.0], [1.0], [3.7039],
            [150.03], [16.0425], zeros(1, 1), "liquid"
        )
        sv = evaluate_state(
            150.0, methane.P_Pa, [1.0], [1.0], [3.7039],
            [150.03], [16.0425], zeros(1, 1), "vapor"
        )
        @test sl.converged && sv.converged
        @test abs(sl.lnphi[1] - sv.lnphi[1]) < 2e-6
    end

    T = 320.0
    x = [0.4, 0.6]
    mm = FIXTURE_M[3:4]
    ss = FIXTURE_SIGMA[3:4]
    ee = FIXTURE_EPSILON[3:4]
    masses = FIXTURE_MASS[3:4]
    kij = zeros(2, 2)
    bubble = bubble_point(T, x, mm, ss, ee, masses, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test all(v -> v > 0.0, bubble.y_vapor)
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=2e-15)
        sl = evaluate_state(T, bubble.P_Pa, x, mm, ss, ee, masses, kij, "liquid")
        sv = evaluate_state(
            T, bubble.P_Pa, bubble.y_vapor, mm, ss, ee, masses, kij, "vapor"
        )
        @test sl.converged && sv.converged
        @test maximum(abs.(log.(x) + sl.lnphi -
                           log.(bubble.y_vapor) - sv.lnphi)) < 3e-6
        @test isapprox(sl.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=2e-5)
        @test isapprox(sv.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=2e-5)
        order = [2, 1]
        reverse_bubble = bubble_point(
            T, x[order], mm[order], ss[order], ee[order],
            masses[order], kij[order, order]
        )
        @test reverse_bubble.converged
        if reverse_bubble.converged
            @test isapprox(reverse_bubble.P_Pa, bubble.P_Pa; rtol=2e-5)
            @test all(isapprox.(reverse_bubble.y_vapor,
                               bubble.y_vapor[order]; rtol=2e-5, atol=2e-7))
        end
    end

    endpoint = bubble_point(T, [1.0, 0.0], mm, ss, ee, masses, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
    end

    abovecritical = bubble_point(
        500.0, [1.0], [1.0], [3.7039], [150.03], [16.0425], zeros(1, 1)
    )
    @test !abovecritical.converged
end

@testset "Input errors" begin
    mm = [1.0]
    ss = [3.7039]
    ee = [150.03]
    mass = [16.0425]
    kk = zeros(1, 1)
    @test_throws DomainError evaluate_pressure(0.0, 1.0, [1.0], mm, ss, ee, kk)
    @test_throws DomainError evaluate_pressure(300.0, -1.0, [1.0], mm, ss, ee, kk)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5], mm, ss, ee, kk)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], mm, [3.0, 4.0], ee, kk)
    @test_throws DomainError evaluate_state(300.0, 0.0, [1.0], mm, ss, ee, mass, kk, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], mm, ss, ee, mass, kk, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5, 0.5], [1.0, 2.0], [3.5, 3.8],
        [150.0, 200.0], [0.0 0.1; 0.0 0.0]
    )
    @test_throws DomainError evaluate_pressure(
        300.0, 1.0, [-0.1, 1.1], [1.0, 2.0], [3.5, 3.8],
        [150.0, 200.0], zeros(2, 2)
    )
end