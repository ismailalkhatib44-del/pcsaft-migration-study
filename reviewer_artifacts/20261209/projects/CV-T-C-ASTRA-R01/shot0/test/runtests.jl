using Test
using TitanPCSAFT

const MODELS = [
    ([1.2414], [3.2992], [89.223], [28.0134], zeros(1, 1)),
    ([1.0], [3.7039], [150.030], [16.0425], zeros(1, 1)),
    ([2.0020], [3.6184], [208.110], [44.0956], zeros(1, 1)),
    ([3.0576], [3.7983], [236.770], [86.1754], zeros(1, 1)),
    ([1.2414, 1.0], [3.2992, 3.7039], [89.223, 150.030],
     [28.0134, 16.0425], [0.0 0.03; 0.03 0.0]),
    ([1.0, 2.0020], [3.7039, 3.6184], [150.030, 208.110],
     [16.0425, 44.0956], zeros(2, 2)),
    ([2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
     [44.0956, 86.1754], zeros(2, 2))
]

@testset "Supplied public reference states" begin
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for row in rows[2:end]
        fields = split(row, ',')
        id = fields[1]
        model = parse(Int, fields[2])
        values = parse.(Float64, fields[3:end])
        T, pressure, x1, rho, z, a, h, s = values
        m, sigma, epsilon, mass, kij = MODELS[model]
        x = length(m) == 1 ? [1.0] : [x1, 1.0 - x1]
        state = evaluate_state(T, pressure, x, m, sigma, epsilon,
                               mass, kij, "stable")
        @testset "$id" begin
            @test state.converged
            @test isapprox(state.rho_mol_m3, rho; rtol=8e-4, atol=0.02)
            @test isapprox(state.Z, z; rtol=8e-4, atol=8e-5)
            @test isapprox(state.Ares_J_mol, a; rtol=1e-3, atol=0.1)
            @test isapprox(state.Hres_J_mol, h; rtol=1e-3, atol=0.3)
            @test isapprox(state.Sres_J_mol_K, s; rtol=3e-3, atol=0.003)
            fixed = evaluate_pressure(T, state.rho_mol_m3, x,
                                      m, sigma, epsilon, kij)
            @test isapprox(fixed.P_Pa, pressure; rtol=2e-8, atol=1e-5)
        end
    end
end

@testset "Dilute limit and regular zero-density evaluation" begin
    m, sigma, epsilon, mass, kij = MODELS[5]
    x = [0.3, 0.7]
    zero_state = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_state(300.0, 1e-3, x, m, sigma,
                            epsilon, mass, kij, "vapor")
    @test isapprox(dilute.Z, 1.0; atol=1e-8)
    @test maximum(abs, dilute.lnphi) < 1e-8
    @test abs(dilute.Ares_J_mol) < 1e-4
    @test abs(dilute.Hres_J_mol) < 1e-4
end

@testset "Thermodynamic identities and composition derivatives" begin
    m, sigma, epsilon, mass, kij = MODELS[6]
    x = [0.35, 0.65]
    T, pressure = 423.15, 6e6
    state = evaluate_state(T, pressure, x, m, sigma, epsilon,
                           mass, kij, "stable")
    rho = state.rho_mol_m3
    dr = 1e-4 * rho
    ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, kij).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, kij).Ares_J_mol
    zfroma = 1.0 + rho * (ap - am) / (2.0 * dr * R * T)
    @test isapprox(zfroma, state.Z; rtol=2e-7, atol=2e-7)

    dT = 1e-3 * T
    atp = evaluate_pressure(T + dT, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    atm = evaluate_pressure(T - dT, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    dAdT = (atp - atm) / (2.0 * dT)
    @test isapprox(-dAdT, state.Sres_J_mol_K; rtol=2e-5, atol=1e-5)
    @test isapprox(state.Hres_J_mol,
                   state.Ares_J_mol + T * state.Sres_J_mol_K +
                   R * T * (state.Z - 1.0); atol=1e-9)
    @test isapprox(state.Sres_PT_J_mol_K,
                   state.Sres_J_mol_K + R * log(state.Z); atol=1e-12)
    @test isapprox(state.Gres_J_mol,
                   state.Hres_J_mol - T * state.Sres_PT_J_mol_K; atol=1e-9)
    @test isapprox(sum(x .* state.lnphi),
                   state.Gres_J_mol / (R * T); atol=1e-11)

    # Perturb component amounts at fixed T and total volume.
    # This independently exercises density and constrained composition changes.
    volume = 1.0 / rho
    dn = 1e-5
    function extensive_A(amounts)
        total = sum(amounts)
        result = evaluate_pressure(T, total / volume, amounts / total,
                                   m, sigma, epsilon, kij)
        return total * result.Ares_J_mol
    end
    for k in 1:2
        np, nm = copy(x), copy(x)
        np[k] += dn
        nm[k] -= dn
        chemical = (extensive_A(np) - extensive_A(nm)) / (2.0 * dn * R * T)
        @test isapprox(chemical, state.lnphi[k] + log(state.Z);
                       atol=2e-7, rtol=2e-7)
    end

    order = [2, 1]
    reversed = evaluate_state(T, pressure, x[order], m[order], sigma[order],
                              epsilon[order], mass[order], kij[order, order], "stable")
    @test isapprox(reversed.rho_mol_m3, rho; rtol=1e-11)
    @test isapprox(reversed.lnphi[order], state.lnphi; atol=1e-10)
end

@testset "Density branches and binary coexistence" begin
    m, sigma, epsilon, mass, kij = MODELS[5]
    x = [0.2, 0.8]
    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma,
                            epsilon, mass, kij, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma,
                           epsilon, mass, kij, "vapor")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    stable = evaluate_state(90.0, 1.5e5, x, m, sigma,
                            epsilon, mass, kij, "stable")
    @test stable.Gres_J_mol <= min(liquid.Gres_J_mol, vapor.Gres_J_mol) + 1e-7

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
    @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
    l = evaluate_state(110.0, bubble.P_Pa, x, m, sigma,
                       epsilon, mass, kij, "liquid")
    v = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor, m, sigma,
                       epsilon, mass, kij, "vapor")
    @test isapprox(l.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=3e-6)
    @test isapprox(v.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=3e-6)
    @test maximum(abs, log.(x) + l.lnphi - log.(bubble.y_vapor) - v.lnphi) < 2e-6

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    @test endpoint.y_vapor == [0.0, 1.0]
    @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
end

@testset "Clear invalid-input rejection" begin
    m, sigma, epsilon, mass, kij = MODELS[5]
    x = [0.2, 0.8]
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(100.0, -1.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(100.0, 100.0, [0.2, 0.7],
                                                 m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(100.0, 100.0, [-0.1, 1.1],
                                                 m, sigma, epsilon, kij)
    @test_throws DimensionMismatch evaluate_pressure(100.0, 100.0, x,
                                                      [1.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(100.0, 100.0, x, m, sigma,
                                                 epsilon, [0.0 0.03; 0.02 0.0])
    @test_throws ArgumentError evaluate_state(100.0, 0.0, x, m, sigma,
                                              epsilon, mass, kij, "liquid")
    @test_throws ArgumentError evaluate_state(100.0, 1e5, x, m, sigma,
                                              epsilon, mass, kij, "unknown")
end