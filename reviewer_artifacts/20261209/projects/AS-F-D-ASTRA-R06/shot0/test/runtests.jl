using Test
using PCSAFT

const COMPONENTS = Dict(
    "N2" => (mass = 28.0134, m = 1.2414, sigma = 3.2992, epsilon = 89.223),
    "CH4" => (mass = 16.0425, m = 1.0000, sigma = 3.7039, epsilon = 150.030),
    "propane" => (mass = 44.0956, m = 2.0020, sigma = 3.6184, epsilon = 208.110),
    "n-hexane" => (mass = 86.1754, m = 3.0576, sigma = 3.7983, epsilon = 236.770),
)

function parameters(names)
    rows = [COMPONENTS[name] for name in names]
    (
        m = [r.m for r in rows],
        sigma = [r.sigma for r in rows],
        epsilon = [r.epsilon for r in rows],
        masses = [r.mass for r in rows],
    )
end

@testset "Supplied public states" begin
    lines = readlines(joinpath(@__DIR__, "public_states.csv"))
    for line in lines[2:end]
        fields = split(line, ','; keepempty = true)
        id = fields[1]
        T, P, x1 = parse.(Float64, fields[2:4])
        names = isempty(fields[6]) ? [fields[5]] : [fields[5], fields[6]]
        par = parameters(names)
        n = length(names)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = kij[2, 1] = parse(Float64, fields[7])
        end
        expected = parse.(Float64, fields[8:12])

        @testset "$id" begin
            result = evaluate_state(
                T, P, x, par.m, par.sigma, par.epsilon, par.masses, kij, "stable",
            )
            @test result.converged
            if result.converged
                # The supplied values are rounded display captures.
                @test isapprox(result.rho_mol_m3, expected[1];
                               rtol = 4.0e-4, atol = 0.03)
                @test isapprox(result.Z, expected[2];
                               rtol = 2.0e-4, atol = 7.0e-5)
                @test isapprox(result.Ares_J_mol, expected[3];
                               rtol = 1.0e-3, atol = 0.03)
                @test isapprox(result.Hres_J_mol, expected[4];
                               rtol = 1.0e-3, atol = 0.10)
                @test isapprox(result.Sres_J_mol_K, expected[5];
                               rtol = 3.0e-3, atol = 0.002)
                pressure = evaluate_pressure(
                    T, result.rho_mol_m3, x,
                    par.m, par.sigma, par.epsilon, kij,
                )
                @test pressure.converged
                @test isapprox(pressure.P_Pa, P; rtol = 2.0e-8, atol = 0.01)
                @test isapprox(
                    result.Hres_J_mol,
                    result.Ares_J_mol + T * result.Sres_J_mol_K +
                    PCSAFT.R * T * (result.Z - 1.0);
                    rtol = 1.0e-11, atol = 1.0e-8,
                )
            end
        end
    end
end

@testset "Thermodynamic derivatives and invariance" begin
    par = parameters(["N2", "CH4"])
    x = [0.35, 0.65]
    kij = [0.0 0.03; 0.03 0.0]
    T, P = 300.0, 5.0e6
    state = evaluate_state(
        T, P, x, par.m, par.sigma, par.epsilon, par.masses, kij, "stable",
    )
    @test state.converged
    if state.converged
        rho = state.rho_mol_m3
        hr = rho * 1.0e-5
        plus = evaluate_pressure(
            T, rho + hr, x, par.m, par.sigma, par.epsilon, kij,
        )
        minus = evaluate_pressure(
            T, rho - hr, x, par.m, par.sigma, par.epsilon, kij,
        )
        zfd = 1.0 + rho * (plus.Ares_J_mol - minus.Ares_J_mol) /
                      (2.0 * hr * PCSAFT.R * T)
        @test isapprox(state.Z, zfd; rtol = 2.0e-7, atol = 2.0e-8)

        ht = 0.002
        plusT = evaluate_pressure(
            T + ht, rho, x, par.m, par.sigma, par.epsilon, kij,
        )
        minusT = evaluate_pressure(
            T - ht, rho, x, par.m, par.sigma, par.epsilon, kij,
        )
        sfd = -(plusT.Ares_J_mol - minusT.Ares_J_mol) / (2.0 * ht)
        @test isapprox(state.Sres_J_mol_K, sfd; rtol = 2.0e-7, atol = 2.0e-7)
        @test isapprox(
            state.Sres_TP_J_mol_K,
            state.Sres_J_mol_K + PCSAFT.R * log(state.Z);
            atol = 1.0e-12,
        )
        @test isapprox(
            sum(x .* state.lnphi),
            state.Gres_J_mol / (PCSAFT.R * T);
            rtol = 1.0e-10, atol = 1.0e-12,
        )

        # Independent finite differences of total residual Helmholtz energy
        # with respect to component mole numbers at fixed physical volume.
        h = 1.0e-6
        for i in 1:2
            np, nm = copy(x), copy(x)
            np[i] += h
            nm[i] -= h
            sp, sm = sum(np), sum(nm)
            ap = evaluate_pressure(
                T, rho * sp, np / sp, par.m, par.sigma, par.epsilon, kij,
            ).Ares_J_mol * sp / (PCSAFT.R * T)
            am = evaluate_pressure(
                T, rho * sm, nm / sm, par.m, par.sigma, par.epsilon, kij,
            ).Ares_J_mol * sm / (PCSAFT.R * T)
            mufd = (ap - am) / (2.0 * h)
            @test isapprox(
                state.lnphi[i], mufd - log(state.Z);
                rtol = 3.0e-6, atol = 3.0e-7,
            )
        end

        order = [2, 1]
        reversed = evaluate_state(
            T, P, x[order], par.m[order], par.sigma[order],
            par.epsilon[order], par.masses[order], kij[order, order], "stable",
        )
        @test reversed.converged
        if reversed.converged
            @test isapprox(state.rho_mol_m3, reversed.rho_mol_m3; rtol = 1.0e-9)
            @test isapprox(state.lnphi[order], reversed.lnphi; rtol = 1.0e-8)
        end
    end
end

@testset "Dilute limits and input validation" begin
    par = parameters(["CH4"])
    x, kij = [1.0], zeros(1, 1)
    zero_state = evaluate_pressure(
        300.0, 0.0, x, par.m, par.sigma, par.epsilon, kij,
    )
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(
        300.0, 1.0e-8, x, par.m, par.sigma, par.epsilon, kij,
    )
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol = 1.0e-10)
    @test abs(dilute.Ares_J_mol) < 1.0e-5

    @test_throws ArgumentError evaluate_pressure(
        0.0, 1.0, x, par.m, par.sigma, par.epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, x, par.m, par.sigma, par.epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5], par.m, par.sigma, par.epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, x, [-1.0], par.sigma, par.epsilon, kij,
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, x, par.m, par.sigma, par.epsilon, par.masses, kij, "stable",
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, x, par.m, par.sigma, par.epsilon, par.masses, kij, "bad",
    )

    pair = parameters(["N2", "CH4"])
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], pair.m, pair.sigma, pair.epsilon,
        [0.0 0.03; 0.01 0.0],
    )

    # An absent component does not affect bulk properties.
    a = evaluate_pressure(
        300.0, 1000.0, [1.0, 0.0], pair.m, pair.sigma, pair.epsilon,
        [0.0 0.03; 0.03 0.0],
    )
    b = evaluate_pressure(
        300.0, 1000.0, [1.0], pair.m[1:1], pair.sigma[1:1],
        pair.epsilon[1:1], zeros(1, 1),
    )
    @test isapprox(a.P_Pa, b.P_Pa; rtol = 1.0e-12)
    @test isapprox(a.Ares_J_mol, b.Ares_J_mol; rtol = 1.0e-12)
end

function check_bubble(T, x, par, kij)
    result = bubble_point(
        T, x, par.m, par.sigma, par.epsilon, par.masses, kij,
    )
    @test result.converged
    if result.converged
        @test isapprox(sum(result.y_vapor), 1.0; atol = 1.0e-12)
        @test all(y -> y >= 0.0, result.y_vapor)
        liquid = evaluate_state(
            T, result.P_Pa, x, par.m, par.sigma, par.epsilon,
            par.masses, kij, "liquid",
        )
        vapor = evaluate_state(
            T, result.P_Pa, result.y_vapor, par.m, par.sigma, par.epsilon,
            par.masses, kij, "vapor",
        )
        @test liquid.converged
        @test vapor.converged
        if liquid.converged && vapor.converged
            @test isapprox(
                liquid.rho_mol_m3, result.rho_liquid_mol_m3; rtol = 4.0e-5,
            )
            @test isapprox(
                vapor.rho_mol_m3, result.rho_vapor_mol_m3; rtol = 4.0e-5,
            )
            for i in eachindex(x)
                if x[i] > 0.0
                    residual = log(x[i]) + liquid.lnphi[i] -
                               log(result.y_vapor[i]) - vapor.lnphi[i]
                    @test abs(residual) < 3.0e-6
                end
            end
        end
    end
    result
end

@testset "Phase equilibrium" begin
    par = parameters(["propane", "n-hexane"])
    kij = zeros(2, 2)
    check_bubble(300.0, [1.0, 0.0], par, kij)
    check_bubble(350.0, [0.4, 0.6], par, kij)

    # A hot pure methane fluid has no distinct saturation solution.
    methane = parameters(["CH4"])
    no_bubble = bubble_point(
        500.0, [1.0], methane.m, methane.sigma, methane.epsilon,
        methane.masses, zeros(1, 1),
    )
    @test !no_bubble.converged
end